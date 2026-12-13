//! The GUI's model of a Sage search, converted to and from the JSON
//! configuration file that `sage.exe` reads.
//!
//! Keys the GUI does not edit (e.g. `bruker_config`, LFQ peak scoring) are kept
//! when a configuration is loaded and written back unchanged.

use sage_core::crosslink::LinkerIon;
use serde_json::{json, Map, Value};

pub use sage_core::crosslink::PrecursorSource;

/// Residues Sage accepts in modification targets and enzyme rules
pub const VALID_AA: &str = "ACDEFGHIKLMNPQRSTVWYUO";

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum TolUnit {
    Ppm,
    Da,
}

impl TolUnit {
    pub fn key(self) -> &'static str {
        match self {
            TolUnit::Ppm => "ppm",
            TolUnit::Da => "da",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Tolerance {
    pub unit: TolUnit,
    pub lo: f64,
    pub hi: f64,
}

impl Tolerance {
    fn ppm(lo: f64, hi: f64) -> Self {
        Self {
            unit: TolUnit::Ppm,
            lo,
            hi,
        }
    }

    fn to_json(&self) -> Value {
        let mut map = Map::new();
        map.insert(self.unit.key().into(), json!([self.lo, self.hi]));
        Value::Object(map)
    }

    fn from_json(v: &Value) -> Option<Self> {
        let (key, range) = v.as_object()?.iter().next()?;
        let unit = match key.as_str() {
            "ppm" => TolUnit::Ppm,
            "da" => TolUnit::Da,
            _ => return None,
        };
        let range = range.as_array()?;
        Some(Self {
            unit,
            lo: range.first()?.as_f64()?,
            hi: range.get(1)?.as_f64()?,
        })
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum ModKind {
    Fixed,
    #[default]
    Variable,
}

#[derive(Clone, Debug, Default)]
pub struct Modification {
    pub target: String,
    pub mass: f64,
    /// Optional ProForma name, e.g. `UNIMOD:35`
    pub name: String,
    pub kind: ModKind,
    /// Variable mods only: maximum occurrences per peptide, 0 = no limit
    pub max_count: u32,
    /// Where on the peptide the residue may be
    pub position: SitePosition,
    /// PROSITE-style motif around the site, e.g. `N-{P}-[ST]`; empty: none
    pub motif: String,
    /// Neutral losses of fragments containing the site, Da, comma-separated
    pub losses: String,
    /// Variable mods only: indexed, at the site library's sites, or a mass offset
    pub search: ModSearch,
}

pub use sage_core::site_rules::SitePosition;

/// How a variable modification is searched
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum ModSearch {
    /// Every modified form indexed
    #[default]
    Indexed,
    /// Indexed at the site library's sites only (`site_mode: library`)
    Library,
    /// Tried at search time (`search_mode: mass_offset`)
    Offset,
}

/// The search choices offered for a variable modification
pub const MOD_SEARCHES: [(ModSearch, &str); 3] =
    [(ModSearch::Indexed, "indexed"), (ModSearch::Library, "library sites"), (ModSearch::Offset, "mass offset")];

pub fn search_label(s: ModSearch) -> &'static str {
    MOD_SEARCHES.iter().find(|(x, _)| *x == s).map_or("indexed", |(_, l)| *l)
}

/// The position choices offered for a modification
pub const SITE_POSITIONS: [(SitePosition, &str); 4] = [
    (SitePosition::Anywhere, "anywhere"),
    (SitePosition::NotNTerm, "not N-term"),
    (SitePosition::NotCTerm, "not C-term"),
    (SitePosition::Internal, "internal"),
];

pub fn position_label(p: SitePosition) -> &'static str {
    SITE_POSITIONS.iter().find(|(x, _)| *x == p).map_or("anywhere", |(_, l)| *l)
}

/// The neutral losses written in `losses` (Da), or what is wrong with them
pub fn parse_losses(losses: &str) -> Result<Vec<f64>, String> {
    losses
        .split([',', ';', ' '])
        .map(str::trim)
        .filter(|x| !x.is_empty())
        .map(|x| match x.parse::<f64>() {
            Ok(v) if v.is_finite() && v > 0.0 => Ok(v),
            _ => Err(format!("`{x}` is not a positive mass")),
        })
        .collect()
}

/// What is wrong with a modification's position, motif or neutral losses
pub fn rule_problem(m: &Modification) -> Option<String> {
    let target = m.target.trim();
    let residue = target.chars().last().filter(|c| c.is_ascii_uppercase());
    if m.position != SitePosition::Anywhere && (target.len() != 1 || residue.is_none()) {
        return Some(format!("`{target}`: a position (not N-/C-term, internal) needs a single residue as the target"));
    }
    if !m.motif.trim().is_empty() {
        match sage_core::site_rules::Motif::parse(m.motif.trim()) {
            Err(e) => return Some(format!("`{target}`: {e}")),
            Ok(motif) => {
                let Some(r) = residue else {
                    return Some(format!("`{target}`: a motif needs a residue as the target"));
                };
                if !motif.site_residues().contains(&(r as u8)) {
                    return Some(format!("`{target}`: the site of motif {} is never {r}", motif.pattern()));
                }
            }
        }
    }
    if m.kind == ModKind::Variable {
        match m.search {
            ModSearch::Offset if !m.motif.trim().is_empty() => {
                return Some(format!("`{target}`: a mass offset is placed on the peptide alone and cannot have a motif"));
            }
            ModSearch::Offset if m.mass == 0.0 => return Some(format!("`{target}`: a mass offset needs a mass")),
            ModSearch::Library if target.len() != 1 || residue.is_none() => {
                return Some(format!("`{target}`: library sites need a single residue as the target"));
            }
            _ => {}
        }
    }
    parse_losses(&m.losses).err().map(|e| format!("`{target}`: neutral loss {e}"))
}

/// A common modification offered in the "Add" menu
pub struct Preset {
    pub label: &'static str,
    pub target: &'static str,
    pub mass: f64,
    pub name: &'static str,
    pub kind: ModKind,
}

pub const PRESETS: &[Preset] = &[
    Preset { label: "Carbamidomethyl (C)", target: "C", mass: 57.021464, name: "UNIMOD:4", kind: ModKind::Fixed },
    Preset { label: "Propionamide (C)", target: "C", mass: 71.037114, name: "UNIMOD:24", kind: ModKind::Fixed },
    Preset { label: "Oxidation (M)", target: "M", mass: 15.994915, name: "UNIMOD:35", kind: ModKind::Variable },
    Preset { label: "Acetyl (protein N-term)", target: "[", mass: 42.010565, name: "UNIMOD:1", kind: ModKind::Variable },
    Preset { label: "Phospho (S)", target: "S", mass: 79.966331, name: "UNIMOD:21", kind: ModKind::Variable },
    Preset { label: "Phospho (T)", target: "T", mass: 79.966331, name: "UNIMOD:21", kind: ModKind::Variable },
    Preset { label: "Phospho (Y)", target: "Y", mass: 79.966331, name: "UNIMOD:21", kind: ModKind::Variable },
    Preset { label: "Deamidated (N)", target: "N", mass: 0.984016, name: "UNIMOD:7", kind: ModKind::Variable },
    Preset { label: "Deamidated (Q)", target: "Q", mass: 0.984016, name: "UNIMOD:7", kind: ModKind::Variable },
    Preset { label: "Gln->pyro-Glu (peptide N-term Q)", target: "^Q", mass: -17.026549, name: "UNIMOD:28", kind: ModKind::Variable },
    Preset { label: "Glu->pyro-Glu (peptide N-term E)", target: "^E", mass: -18.010565, name: "UNIMOD:27", kind: ModKind::Variable },
    Preset { label: "GlyGly / ubiquitin remnant (K)", target: "K", mass: 114.042927, name: "UNIMOD:121", kind: ModKind::Variable },
    Preset { label: "Methyl (K)", target: "K", mass: 14.01565, name: "UNIMOD:34", kind: ModKind::Variable },
    Preset { label: "Methyl (R)", target: "R", mass: 14.01565, name: "UNIMOD:34", kind: ModKind::Variable },
    Preset { label: "Dimethyl (K)", target: "K", mass: 28.0313, name: "UNIMOD:36", kind: ModKind::Variable },
    Preset { label: "Acetyl (K)", target: "K", mass: 42.010565, name: "UNIMOD:1", kind: ModKind::Variable },
    Preset { label: "TMT 6/10/11-plex (K)", target: "K", mass: 229.162932, name: "UNIMOD:737", kind: ModKind::Fixed },
    Preset { label: "TMT 6/10/11-plex (peptide N-term)", target: "^", mass: 229.162932, name: "UNIMOD:737", kind: ModKind::Fixed },
    Preset { label: "TMTpro 16/18-plex (K)", target: "K", mass: 304.207146, name: "UNIMOD:2016", kind: ModKind::Fixed },
    Preset { label: "TMTpro 16/18-plex (peptide N-term)", target: "^", mass: 304.207146, name: "UNIMOD:2016", kind: ModKind::Fixed },
];

/// Crosslinker monolinks: one end of the linker on the protein, the other
/// quenched by water (hydrolyzed), ammonia (amidated) or Tris, i.e. the
/// linker mass plus H2O, NH3 or C4H11NO3. Offered on K; change the target for
/// S, T, Y or the protein N-terminus. Unimod's names where it has the
/// monolink; its ammonia-quenched DSPP/TBDSPP (UNIMOD:2061, 225.990534) is one
/// hydrogen short of PhoX + NH3, so that one goes by its mass. Zero-length
/// reagents (EDC, DMTMM) leave nothing behind, and SDA's diazirine end has no
/// such quenched forms.
pub const MONOLINKS: &[Preset] = &[
    Preset { label: "DSS/BS3 monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 156.078644, name: "UNIMOD:1020", kind: ModKind::Variable },
    Preset { label: "DSS/BS3 monolink, NH3-quenched (amidated) (K)", target: "K", mass: 155.094629, name: "UNIMOD:1789", kind: ModKind::Variable },
    Preset { label: "DSS/BS3 monolink, Tris-quenched (K)", target: "K", mass: 259.141973, name: "UNIMOD:1877", kind: ModKind::Variable },
    Preset { label: "DSG/BS2G monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 114.031694, name: "UNIMOD:1907", kind: ModKind::Variable },
    Preset { label: "DSG/BS2G monolink, NH3-quenched (amidated) (K)", target: "K", mass: 113.047679, name: "UNIMOD:1906", kind: ModKind::Variable },
    Preset { label: "DSG/BS2G monolink, Tris-quenched (K)", target: "K", mass: 217.095023, name: "UNIMOD:1908", kind: ModKind::Variable },
    Preset { label: "DSSO monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 176.01433, name: "UNIMOD:1878", kind: ModKind::Variable },
    Preset { label: "DSSO monolink, NH3-quenched (amidated) (K)", target: "K", mass: 175.030314, name: "UNIMOD:1879", kind: ModKind::Variable },
    Preset { label: "DSSO monolink, Tris-quenched (K)", target: "K", mass: 279.077658, name: "UNIMOD:1880", kind: ModKind::Variable },
    Preset { label: "DSBU monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 214.095357, name: "UNIMOD:1888", kind: ModKind::Variable },
    Preset { label: "DSBU monolink, NH3-quenched (amidated) (K)", target: "K", mass: 213.111341, name: "UNIMOD:1887", kind: ModKind::Variable },
    Preset { label: "DSBU monolink, Tris-quenched (K)", target: "K", mass: 317.158686, name: "UNIMOD:1889", kind: ModKind::Variable },
    Preset { label: "DSAU monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 158.032757, name: "", kind: ModKind::Variable },
    Preset { label: "DSAU monolink, NH3-quenched (amidated) (K)", target: "K", mass: 157.048741, name: "", kind: ModKind::Variable },
    Preset { label: "DSAU monolink, Tris-quenched (K)", target: "K", mass: 261.096085, name: "", kind: ModKind::Variable },
    Preset { label: "DSPU monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 186.064057, name: "", kind: ModKind::Variable },
    Preset { label: "DSPU monolink, NH3-quenched (amidated) (K)", target: "K", mass: 185.080041, name: "", kind: ModKind::Variable },
    Preset { label: "DSPU monolink, Tris-quenched (K)", target: "K", mass: 289.127385, name: "", kind: ModKind::Variable },
    Preset { label: "cliXlink monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 285.067094, name: "", kind: ModKind::Variable },
    Preset { label: "cliXlink monolink, NH3-quenched (amidated) (K)", target: "K", mass: 284.083078, name: "", kind: ModKind::Variable },
    Preset { label: "cliXlink monolink, Tris-quenched (K)", target: "K", mass: 388.130422, name: "", kind: ModKind::Variable },
    Preset { label: "PhoX/TBDSPP monolink, H2O-quenched (hydrolyzed) (K)", target: "K", mass: 227.982375, name: "UNIMOD:2059", kind: ModKind::Variable },
    Preset { label: "PhoX/TBDSPP monolink, NH3-quenched (amidated) (K)", target: "K", mass: 226.998359, name: "", kind: ModKind::Variable },
    Preset { label: "PhoX/TBDSPP monolink, Tris-quenched (K)", target: "K", mass: 331.045704, name: "UNIMOD:2060", kind: ModKind::Variable },
];

/// The crosslinker(s) a monolink preset belongs to: `DSSO`, `PhoX/TBDSPP`
pub fn monolink_group_of(m: &Preset) -> &'static str {
    m.label.split(" monolink").next().unwrap_or(m.label)
}

/// What quenched a monolink preset: `+H2O`, `+NH3` or `+Tris`
pub fn monolink_quencher(m: &Preset) -> &'static str {
    if m.label.contains("H2O") {
        "+H2O"
    } else if m.label.contains("NH3") {
        "+NH3"
    } else {
        "+Tris"
    }
}

impl From<&Preset> for Modification {
    fn from(p: &Preset) -> Self {
        Self {
            target: p.target.into(),
            mass: p.mass,
            name: p.name.into(),
            kind: p.kind,
            max_count: 0,
            // phospho: the phosphate leaves S and T fragments as H3PO4
            losses: if p.name == "UNIMOD:21" && matches!(p.target, "S" | "T") { "97.976896".into() } else { String::new() },
            ..Default::default()
        }
    }
}

/// Check a modification target such as `C`, `^`, `^Q`, `$`, `[`, `]M`
pub fn check_target(target: &str) -> Result<(), String> {
    let mut chars = target.chars();
    let first = chars.next().ok_or("target is empty")?;
    let rest: Vec<char> = chars.collect();
    let aa_ok = |c: char| VALID_AA.contains(c);
    match first {
        '^' | '$' | '[' | ']' => match rest[..] {
            [] => Ok(()),
            [c] if aa_ok(c) => Ok(()),
            _ => Err(format!("`{target}`: a terminus may be followed by at most one amino acid")),
        },
        c if rest.is_empty() && aa_ok(c) => Ok(()),
        _ => Err(format!(
            "`{target}`: use one amino acid ({VALID_AA}) or a terminus (^ $ [ ]) with an optional amino acid"
        )),
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Reagent {
    Dss,
    Bs3,
    Dsg,
    Bs2g,
    Dsso,
    Dsbu,
    Dsau,
    Dspu,
    Edc,
    Dmtmm,
    Clixlink,
    Phox,
    Tbdspp,
    Sda,
    Tg2,
    Disulfide,
    Custom,
}

impl Reagent {
    pub const ALL: [Reagent; 17] = [
        Reagent::Dss,
        Reagent::Bs3,
        Reagent::Dsg,
        Reagent::Bs2g,
        Reagent::Dsso,
        Reagent::Dsbu,
        Reagent::Dsau,
        Reagent::Dspu,
        Reagent::Edc,
        Reagent::Dmtmm,
        Reagent::Clixlink,
        Reagent::Phox,
        Reagent::Tbdspp,
        Reagent::Sda,
        Reagent::Tg2,
        Reagent::Disulfide,
        Reagent::Custom,
    ];

    pub fn key(self) -> &'static str {
        match self {
            Reagent::Dss => "dss",
            Reagent::Bs3 => "bs3",
            Reagent::Dsg => "dsg",
            Reagent::Bs2g => "bs2g",
            Reagent::Dsso => "dsso",
            Reagent::Dsbu => "dsbu",
            Reagent::Dsau => "dsau",
            Reagent::Dspu => "dspu",
            Reagent::Edc => "edc",
            Reagent::Dmtmm => "dmtmm",
            Reagent::Clixlink => "clixlink",
            Reagent::Phox => "phox",
            Reagent::Tbdspp => "tbdspp",
            Reagent::Sda => "sda",
            Reagent::Tg2 => "tg2",
            Reagent::Disulfide => "disulfide",
            Reagent::Custom => "custom",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Reagent::Dss => "DSS (138.068 Da, non-cleavable)",
            Reagent::Bs3 => "BS3 (138.068 Da, non-cleavable)",
            Reagent::Dsg => "DSG (96.021 Da, non-cleavable)",
            Reagent::Bs2g => "BS2G (96.021 Da, non-cleavable)",
            Reagent::Dsso => "DSSO (158.004 Da, MS-cleavable)",
            Reagent::Dsbu => "DSBU (196.085 Da, MS-cleavable)",
            Reagent::Dsau => "DSAU (140.022 Da, MS-cleavable)",
            Reagent::Dspu => "DSPU (168.053 Da, MS-cleavable)",
            Reagent::Edc => "EDC (zero-length, -18.011 Da)",
            Reagent::Dmtmm => "DMTMM (zero-length, -18.011 Da)",
            Reagent::Clixlink => "cliXlink (267.057 Da, MS-cleavable, asymmetric)",
            Reagent::Phox => "PhoX / DSPP (209.972 Da, non-cleavable, IMAC-enrichable)",
            Reagent::Tbdspp => "TBDSPP / tBu-PhoX (209.972 Da once TFA has removed the tBu groups)",
            Reagent::Sda => "SDA / sulfo-SDA (82.042 Da, photo-crosslinker: amine to any residue)",
            Reagent::Tg2 => "TG2 / transglutaminase 2 (-17.027 Da, enzymatic: lysine to glutamine)",
            Reagent::Disulfide => "Disulfide bond (S-S, -2.016 Da, cysteine to cysteine)",
            Reagent::Custom => "Custom mass",
        }
    }

    pub fn is_cleavable(self) -> bool {
        self.stubs().is_some()
    }

    /// Linker mass of a preset (Da), as in `sage_core::crosslink::Reagent::mass`
    pub fn mass(self) -> Option<f64> {
        match self {
            Reagent::Dss | Reagent::Bs3 => Some(138.06808),
            Reagent::Dsg | Reagent::Bs2g => Some(96.02113),
            Reagent::Dsso => Some(158.00376),
            Reagent::Dsbu => Some(196.08479),
            Reagent::Dsau => Some(140.02219),
            Reagent::Dspu => Some(168.05349),
            Reagent::Edc | Reagent::Dmtmm => Some(-18.010565),
            Reagent::Clixlink => Some(267.05653),
            Reagent::Phox | Reagent::Tbdspp => Some(209.97181),
            Reagent::Sda => Some(82.04186),
            Reagent::Tg2 => Some(-17.026549),
            Reagent::Disulfide => Some(-2.01565),
            Reagent::Custom => None,
        }
    }

    /// Preset `(short, long, alt)` stub masses of an MS-cleavable reagent
    /// (for an asymmetric one, its first arm)
    pub fn stubs(self) -> Option<(f64, f64, &'static [f64])> {
        match self {
            Reagent::Dsso | Reagent::Clixlink => Some((54.01056, 103.9932, &[85.98264])),
            Reagent::Dsbu => Some((85.05276, 111.03203, &[])),
            Reagent::Dsau => Some((57.02146, 83.00073, &[])),
            Reagent::Dspu => Some((71.03711, 97.01638, &[])),
            _ => None,
        }
    }

    /// The row of its monolinks in [`MONOLINKS`] (none for zero-length
    /// reagents, SDA and a custom mass)
    pub fn monolink_group(self) -> Option<&'static str> {
        match self {
            Reagent::Dss | Reagent::Bs3 => Some("DSS/BS3"),
            Reagent::Dsg | Reagent::Bs2g => Some("DSG/BS2G"),
            Reagent::Dsso => Some("DSSO"),
            Reagent::Dsbu => Some("DSBU"),
            Reagent::Dsau => Some("DSAU"),
            Reagent::Dspu => Some("DSPU"),
            Reagent::Clixlink => Some("cliXlink"),
            Reagent::Phox | Reagent::Tbdspp => Some("PhoX/TBDSPP"),
            Reagent::Edc | Reagent::Dmtmm | Reagent::Sda | Reagent::Tg2 | Reagent::Disulfide | Reagent::Custom => None,
        }
    }

    /// The same reagent in Sage's settings (`None` for a custom mass)
    pub fn core(self) -> Option<sage_core::crosslink::Reagent> {
        serde_json::from_value(serde_json::Value::String(self.key().into())).ok()
    }

    /// The preset's diagnostic ions (Sage's `Reagent::linker_ions`; none for a custom mass)
    pub fn linker_ions(self) -> Vec<LinkerIon> {
        self.core().map(sage_core::crosslink::Reagent::linker_ions).unwrap_or_default()
    }

    /// Asymmetric cleavable reagents: the stubs of the second arm
    pub fn second_arm(self) -> Option<(f64, f64, &'static [f64])> {
        match self {
            // the alkyne-tagged arm: alkene / sulfenic acid / thiol
            Reagent::Clixlink => Some((163.06333, 213.04596, &[195.0354])),
            _ => None,
        }
    }

    /// Default `(site1, site2)` for reagents with two different reactive ends
    pub fn sites(self) -> Option<(Site, Site)> {
        match self {
            Reagent::Edc | Reagent::Dmtmm => Some((
                Site { residues: "K".into(), protein_nterm: true, protein_cterm: false },
                Site { residues: "DE".into(), protein_nterm: false, protein_cterm: true },
            )),
            // the NHS ester takes amines (and S, T, Y); the diazirine's carbene any residue
            Reagent::Sda => Some((
                Site { residues: "KSTY".into(), protein_nterm: true, protein_cterm: false },
                Site { residues: sage_core::crosslink::SDA_CARBENE.into(), protein_nterm: false, protein_cterm: false },
            )),
            // transglutaminase: a lysine's amine to a glutamine's amide
            Reagent::Tg2 => Some((
                Site { residues: "K".into(), protein_nterm: false, protein_cterm: false },
                Site { residues: "Q".into(), protein_nterm: false, protein_cterm: false },
            )),
            _ => None,
        }
    }
}

/// What one end of a heterobifunctional linker reacts with
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub residues: String,
    pub protein_nterm: bool,
    pub protein_cterm: bool,
}

impl Site {
    /// Sage's notation: residue letters, `[` protein N-terminus, `]` protein C-terminus
    pub fn to_spec(&self) -> String {
        let mut s = self.residues.clone();
        if self.protein_nterm {
            s.push('[');
        }
        if self.protein_cterm {
            s.push(']');
        }
        s
    }

    pub fn from_spec(spec: &str) -> Self {
        Site {
            residues: spec.chars().filter(char::is_ascii_alphabetic).collect(),
            protein_nterm: spec.contains('['),
            protein_cterm: spec.contains(']'),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Backend {
    Cpu,
    Reflect,
    Gpu,
    Auto,
}

impl Backend {
    pub const ALL: [Backend; 4] = [Backend::Cpu, Backend::Reflect, Backend::Gpu, Backend::Auto];

    pub fn key(self) -> &'static str {
        match self {
            Backend::Cpu => "cpu",
            Backend::Reflect => "reflect",
            Backend::Gpu => "gpu",
            Backend::Auto => "auto",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Crosslink {
    pub enabled: bool,
    pub reagent: Reagent,
    pub custom_mass: f64,
    pub custom_cleavable: bool,
    /// Fragment (stub) masses of an MS-cleavable linker, preset or custom
    pub stub_short: f64,
    pub stub_long: f64,
    /// Extra stub masses, comma separated
    pub stub_alt: String,
    /// Custom cleavable linkers: the two arms leave different stubs
    pub asymmetric: bool,
    /// Asymmetric linkers: stubs of the second arm
    pub stub2_short: f64,
    pub stub2_long: f64,
    pub stub2_alt: String,
    /// Homobifunctional: residues both ends react with
    pub residues: String,
    pub protein_nterm: bool,
    /// Heterobifunctional: each end reacts with a different group
    pub two_sites: bool,
    pub site1: Site,
    pub site2: Site,
    /// On equal scores, link the K (or protein N-terminus) rather than an S,
    /// T or Y (Sage's `favor_lysine`)
    pub favor_lysine: bool,
    pub allow_cterm_residue: bool,
    pub loop_links: bool,
    pub candidates: u32,
    pub min_chain_peaks: u32,
    pub require_complete_doublets: bool,
    /// Learn each run's precursor mass error and keep matches within it
    pub precursor_window: bool,
    /// Check each pair's retention time against a model learned from the
    /// run's confident pairs; matches far off keep q = 1 (on by default)
    pub retention_time: bool,
    /// The precursors each MS2 spectrum is searched at (Sage's `precursors`)
    pub precursors: PrecursorSource,
    /// `precursors` file: the lists' files or folders, one per line
    pub precursor_lists: String,
    pub backend: Backend,
    pub chain_survivors: u32,
    /// Also run a linear peptide search (results.sage.tsv)
    pub linear_search: bool,
    /// With the linear search: search for crosslinks only in the proteins
    /// it finds (LinearProteins.fasta)
    pub linear_proteins: bool,
    /// With the linear search: search for crosslinks only the spectra it
    /// does not explain (no linear match at 1% FDR)
    pub skip_linear_spectra: bool,
    /// Non-cleavable: matched linker-carrying ions required per chain
    pub min_linked_peaks: u32,
    /// Also search multivalent species (several linkers), up to `valency` linkers
    pub multivalent: bool,
    pub valency: u8,
    /// Isotope-labelled linker: also search (and quantify) its heavy form,
    /// `heavy_shift` Da heavier
    pub heavy_linker: bool,
    pub heavy_shift: f64,
    /// The crosslinker's diagnostic ions (a preset's to start with)
    pub diagnostic_ions: Vec<LinkerIon>,
    /// Add the bonus of each diagnostic ion found to its match's FDR score
    pub diagnostic_scoring: bool,
    /// Disulfides: also match the ions of a broken S-S bond (Sage's
    /// `cleaved_disulfide_ions`, off by default)
    pub cleaved_disulfide_ions: bool,
    /// Disulfides: ETD/EThcD spectra, pairs found from their released
    /// peptides (Sage's `disulfide_etd`, off by default)
    pub disulfide_etd: bool,
    /// Match heavy fragments at their isotope peaks too (Sage's
    /// `fragment_isotopes`); `None`: Sage's default, on for disulfides only
    pub fragment_isotopes: Option<bool>,
}

impl Default for Crosslink {
    fn default() -> Self {
        let (site1, site2) = Reagent::Edc.sites().unwrap();
        Self {
            enabled: false,
            reagent: Reagent::Dss,
            custom_mass: 138.06808,
            custom_cleavable: false,
            stub_short: 54.01056,
            stub_long: 103.9932,
            stub_alt: String::new(),
            asymmetric: false,
            stub2_short: 163.06333,
            stub2_long: 213.04596,
            stub2_alt: String::new(),
            residues: "K".into(),
            two_sites: false,
            site1,
            site2,
            protein_nterm: true,
            favor_lysine: true,
            allow_cterm_residue: false,
            loop_links: true,
            candidates: 30,
            min_chain_peaks: 3,
            require_complete_doublets: false,
            precursor_window: true,
            retention_time: true,
            precursors: PrecursorSource::Ms1,
            precursor_lists: String::new(),
            backend: Backend::Cpu,
            chain_survivors: 20000,
            linear_search: true,
            linear_proteins: false,
            skip_linear_spectra: false,
            min_linked_peaks: 2,
            multivalent: false,
            valency: 2,
            heavy_linker: false,
            heavy_shift: 4.0 * sage_core::crosslink::DEUTERIUM_SHIFT as f64,
            diagnostic_ions: Reagent::Dss.linker_ions(),
            diagnostic_scoring: sage_core::crosslink::CrosslinkSettings::default().diagnostic_scoring,
            cleaved_disulfide_ions: sage_core::crosslink::CrosslinkSettings::default().cleaved_disulfide_ions,
            disulfide_etd: false,
            fragment_isotopes: None,
        }
    }
}

impl Crosslink {
    /// Is the selected linker MS-cleavable (a cleavable preset, or custom with stubs)?
    pub fn is_cleavable(&self) -> bool {
        self.reagent.is_cleavable() || (self.reagent == Reagent::Custom && self.custom_cleavable)
    }

    /// Mass the linker adds to the peptide pair (Da)
    pub fn linker_mass(&self) -> f64 {
        self.reagent.mass().unwrap_or(self.custom_mass)
    }

    /// Are heavy fragments matched at their isotope peaks too? The choice
    /// made, else Sage's default: for disulfides only
    pub fn fragment_isotopes_on(&self) -> bool {
        self.fragment_isotopes.unwrap_or(self.reagent == Reagent::Disulfide)
    }

    /// A disulfide links cysteines to each other: set the sites to C, both
    /// ends alike, no protein N-terminus
    pub fn cysteine_sites(&mut self) {
        self.two_sites = false;
        self.residues = "C".into();
        self.protein_nterm = false;
    }

    /// `precursor_lists`, one path per line, blank lines left out
    pub fn precursor_list_paths(&self) -> Vec<String> {
        self.precursor_lists.lines().map(str::trim).filter(|l| !l.is_empty()).map(String::from).collect()
    }

    /// Can `favor_lysine` change anything: does an end of the linker react
    /// with K and with S, T or Y? Sage's own rule, on these settings.
    pub fn favor_lysine_applies(&self) -> bool {
        let mut on = self.clone();
        on.favor_lysine = true;
        serde_json::from_value::<sage_core::crosslink::CrosslinkSettings>(on.to_json())
            .is_ok_and(|x| sage_core::crosslink::AmineFavor::of(&x).any())
    }

    /// Does the linker leave different stubs on its two arms?
    pub fn has_second_arm(&self) -> bool {
        match self.reagent {
            Reagent::Custom => self.custom_cleavable && self.asymmetric,
            r => r.second_arm().is_some(),
        }
    }

    /// Load the selected preset's stub masses (no change for non-cleavable / custom)
    pub fn reset_stubs(&mut self) {
        let list = |alt: &[f64]| alt.iter().map(f64::to_string).collect::<Vec<_>>().join(", ");
        if let Some((short, long, alt)) = self.reagent.stubs() {
            self.stub_short = short;
            self.stub_long = long;
            self.stub_alt = list(alt);
        }
        if let Some((short, long, alt)) = self.reagent.second_arm() {
            self.stub2_short = short;
            self.stub2_long = long;
            self.stub2_alt = list(alt);
        }
    }

    /// Load the selected preset's diagnostic ions (none for a custom mass)
    pub fn reset_diagnostic(&mut self) {
        self.diagnostic_ions = self.reagent.linker_ions();
    }

    /// Do the diagnostic ions differ from the preset's? (A custom reagent's
    /// count as changed when there are any.)
    pub fn diagnostic_edited(&self) -> bool {
        self.diagnostic_ions != self.reagent.linker_ions()
    }

    /// Have the stub masses of a cleavable preset been changed from its defaults?
    pub fn stubs_edited(&self) -> bool {
        let Some(first) = self.reagent.stubs() else {
            return false;
        };
        let same = |a: f64, b: f64| (a - b).abs() < 1e-6;
        let arm_same = |(short, long, alt): (f64, f64, &[f64]), (s, l, a): (f64, f64, &str)| {
            same(s, short)
                && same(l, long)
                && parse_list(a).is_ok_and(|v| v.len() == alt.len() && v.iter().zip(alt).all(|(x, y)| same(*x, *y)))
        };
        let first_same = arm_same(first, (self.stub_short, self.stub_long, &self.stub_alt));
        let second_same = self
            .reagent
            .second_arm()
            .is_none_or(|second| arm_same(second, (self.stub2_short, self.stub2_long, &self.stub2_alt)));
        !(first_same && second_same)
    }

    fn stubs_json(&self) -> Value {
        let mut stubs = json!({
            "short": self.stub_short,
            "long": self.stub_long,
            "alt": parse_list(&self.stub_alt).unwrap_or_default(),
        });
        if self.has_second_arm() {
            stubs["other"] = json!({
                "short": self.stub2_short,
                "long": self.stub2_long,
                "alt": parse_list(&self.stub2_alt).unwrap_or_default(),
            });
        }
        stubs
    }

    fn to_json(&self) -> Value {
        let mut m = Map::new();
        if self.reagent == Reagent::Custom {
            m.insert("mass".into(), json!(self.custom_mass));
            if self.custom_cleavable {
                m.insert("cleavable".into(), self.stubs_json());
            }
        } else {
            m.insert("reagent".into(), json!(self.reagent.key()));
            // Preset stubs are implied by the reagent; write them only when edited
            if self.stubs_edited() {
                m.insert("cleavable".into(), self.stubs_json());
            }
        }
        if self.reagent == Reagent::Disulfide {
            // cysteine to cysteine, whatever the fields say (as Sage reads it)
            m.insert("residues".into(), json!("C"));
            m.insert("protein_nterm".into(), json!(false));
            // only when not Sage's defaults
            if self.cleaved_disulfide_ions {
                m.insert("cleaved_disulfide_ions".into(), json!(true));
            }
            if self.disulfide_etd {
                m.insert("disulfide_etd".into(), json!(true));
            }
        } else if self.two_sites {
            m.insert("site1".into(), json!(self.site1.to_spec()));
            m.insert("site2".into(), json!(self.site2.to_spec()));
        } else {
            m.insert("residues".into(), json!(self.residues));
            m.insert("protein_nterm".into(), json!(self.protein_nterm));
        }
        // only when off (on is Sage's default), so configs still run in an older sage.exe
        if !self.favor_lysine {
            m.insert("favor_lysine".into(), json!(false));
        }
        m.insert("allow_cterm_residue".into(), json!(self.allow_cterm_residue));
        m.insert("loop_links".into(), json!(self.loop_links));
        m.insert("candidates".into(), json!(self.candidates));
        m.insert("min_chain_peaks".into(), json!(self.min_chain_peaks));
        m.insert(
            "require_complete_doublets".into(),
            json!(self.require_complete_doublets),
        );
        m.insert("precursor_window".into(), json!(self.precursor_window));
        // only when off (on is the default; older versions do not know it)
        if !self.retention_time {
            m.insert("retention_time".into(), json!(false));
        }
        // only when not Sage's default (`ms1`)
        if self.precursors != PrecursorSource::Ms1 {
            m.insert("precursors".into(), json!(self.precursors.key()));
        }
        if self.precursors == PrecursorSource::File {
            m.insert("precursor_lists".into(), json!(self.precursor_list_paths()));
        }
        m.insert("backend".into(), json!(self.backend.key()));
        m.insert("chain_survivors".into(), json!(self.chain_survivors));
        // always written: Sage turns the linear search on when it is absent
        m.insert("linear_search".into(), json!(self.linear_search));
        // only when on (off is Sage's default), and only with the linear search
        if self.linear_search && self.linear_proteins {
            m.insert("linear_proteins".into(), json!(true));
        }
        if self.linear_search && self.skip_linear_spectra {
            m.insert("skip_linear_spectra".into(), json!(true));
        }
        // Sage's default (2) is left out, so configs still run in an older sage.exe
        if self.min_linked_peaks != 2 {
            m.insert("min_linked_peaks".into(), json!(self.min_linked_peaks));
        }
        // only when on (off is Sage's default)
        if self.multivalent {
            m.insert("multivalent".into(), json!(self.valency));
        }
        if self.heavy_linker {
            m.insert("heavy_linker".into(), f32_json(self.heavy_shift));
        }
        // a preset's own diagnostic ions are implied by its reagent: written
        // only when changed, and the scoring only when not Sage's default
        if self.diagnostic_edited() {
            m.insert("diagnostic_ions".into(), json!(self.diagnostic_ions));
        }
        if self.diagnostic_scoring != sage_core::crosslink::CrosslinkSettings::default().diagnostic_scoring {
            m.insert("diagnostic_scoring".into(), json!(self.diagnostic_scoring));
        }
        // only once chosen (absent, Sage decides by the reagent)
        if let Some(on) = self.fragment_isotopes {
            m.insert("fragment_isotopes".into(), json!(on));
        }
        Value::Object(m)
    }

    fn from_json(v: &Map<String, Value>) -> Self {
        let mut c = Crosslink {
            enabled: true,
            ..Default::default()
        };
        if let Some(r) = v.get("reagent").and_then(Value::as_str) {
            if let Some(r) = Reagent::ALL.iter().find(|x| x.key() == r) {
                c.reagent = *r;
            }
        } else if let Some(mass) = v.get("mass").and_then(Value::as_f64) {
            c.reagent = Reagent::Custom;
            c.custom_mass = mass;
        }
        c.reset_stubs();
        c.reset_diagnostic();
        if let Some(list) = v.get("diagnostic_ions") {
            if let Ok(ions) = serde_json::from_value::<Vec<LinkerIon>>(list.clone()) {
                c.diagnostic_ions = ions;
            }
        }
        c.diagnostic_scoring = bool_or(v.get("diagnostic_scoring"), c.diagnostic_scoring);
        if let Some(stubs) = v.get("cleavable").and_then(Value::as_object) {
            c.custom_cleavable = c.reagent == Reagent::Custom;
            c.stub_short = f64_or(stubs.get("short"), c.stub_short);
            c.stub_long = f64_or(stubs.get("long"), c.stub_long);
            let list = |v: Option<&Value>| {
                v.and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(Value::as_f64).map(|x| x.to_string()).collect::<Vec<_>>().join(", "))
                    .unwrap_or_default()
            };
            // Sage's default `alt` is empty, not the preset's
            c.stub_alt = list(stubs.get("alt"));
            if let Some(other) = stubs.get("other").and_then(Value::as_object) {
                c.asymmetric = true;
                c.stub2_short = f64_or(other.get("short"), c.stub2_short);
                c.stub2_long = f64_or(other.get("long"), c.stub2_long);
                c.stub2_alt = list(other.get("alt"));
            }
        }
        if let Some(r) = v.get("residues").and_then(Value::as_str) {
            c.residues = r.into();
        }
        c.protein_nterm = bool_or(v.get("protein_nterm"), c.protein_nterm);
        if let (Some(s1), Some(s2)) = (
            v.get("site1").and_then(Value::as_str),
            v.get("site2").and_then(Value::as_str),
        ) {
            c.two_sites = true;
            c.site1 = Site::from_spec(s1);
            c.site2 = Site::from_spec(s2);
        } else if let Some((s1, s2)) = c.reagent.sites() {
            c.two_sites = true;
            c.site1 = s1;
            c.site2 = s2;
        }
        if c.reagent == Reagent::Disulfide {
            c.cysteine_sites();
        }
        c.cleaved_disulfide_ions = bool_or(v.get("cleaved_disulfide_ions"), c.cleaved_disulfide_ions);
        c.fragment_isotopes = v.get("fragment_isotopes").and_then(Value::as_bool);
        c.disulfide_etd = bool_or(v.get("disulfide_etd"), c.disulfide_etd);
        c.favor_lysine = bool_or(v.get("favor_lysine"), c.favor_lysine);
        c.allow_cterm_residue = bool_or(v.get("allow_cterm_residue"), c.allow_cterm_residue);
        c.loop_links = bool_or(v.get("loop_links"), c.loop_links);
        c.candidates = u32_or(v.get("candidates"), c.candidates);
        c.min_chain_peaks = u32_or(v.get("min_chain_peaks"), c.min_chain_peaks);
        c.require_complete_doublets =
            bool_or(v.get("require_complete_doublets"), c.require_complete_doublets);
        c.precursor_window = bool_or(v.get("precursor_window"), c.precursor_window);
        c.retention_time = bool_or(v.get("retention_time"), c.retention_time);
        if let Some(p) = v.get("precursors").and_then(Value::as_str) {
            if let Some(p) = PrecursorSource::ALL.iter().find(|x| x.key() == p) {
                c.precursors = *p;
            }
        }
        if let Some(lists) = v.get("precursor_lists").and_then(Value::as_array) {
            c.precursor_lists = lists.iter().filter_map(Value::as_str).collect::<Vec<_>>().join("\n");
        }
        if let Some(b) = v.get("backend").and_then(Value::as_str) {
            if let Some(b) = Backend::ALL.iter().find(|x| x.key() == b) {
                c.backend = *b;
            }
        }
        c.chain_survivors = u32_or(v.get("chain_survivors"), c.chain_survivors);
        c.linear_search = bool_or(v.get("linear_search"), c.linear_search);
        c.linear_proteins = bool_or(v.get("linear_proteins"), false);
        c.skip_linear_spectra = bool_or(v.get("skip_linear_spectra"), false);
        c.min_linked_peaks = u32_or(v.get("min_linked_peaks"), c.min_linked_peaks);
        if let Some(n) = v.get("multivalent").and_then(Value::as_u64) {
            c.multivalent = true;
            c.valency = (n as u8).clamp(2, sage_core::crosslink::MAX_VALENCY);
        }
        if let Some(x) = v.get("heavy_linker").and_then(Value::as_f64) {
            c.heavy_linker = true;
            c.heavy_shift = x;
        }
        c
    }
}

/// The isobaric label type (`quant.tmt`): FragPipe's label types, or
/// reporter masses of one's own
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tmt {
    None,
    Tmt0,
    Tmt2,
    Tmt6,
    Tmt10,
    Tmt11,
    Tmt16,
    Tmt18,
    Tmt35,
    IodoTmt6,
    Itraq4,
    Itraq8,
    Sclip6,
    Ibt16,
    DiLeu12,
    DiLeu1,
    DeAla13,
    Trp2,
    /// Reporter m/z given (`{"User": [...]}`)
    Custom,
}

impl Tmt {
    pub const ALL: [Tmt; 19] = [
        Tmt::None,
        Tmt::Tmt0,
        Tmt::Tmt2,
        Tmt::Tmt6,
        Tmt::Tmt10,
        Tmt::Tmt11,
        Tmt::Tmt16,
        Tmt::Tmt18,
        Tmt::Tmt35,
        Tmt::IodoTmt6,
        Tmt::Itraq4,
        Tmt::Itraq8,
        Tmt::Sclip6,
        Tmt::Ibt16,
        Tmt::DiLeu12,
        Tmt::DiLeu1,
        Tmt::DeAla13,
        Tmt::Trp2,
        Tmt::Custom,
    ];

    /// Name used in the Sage JSON, `None` for no TMT quantification (and for
    /// custom masses, written as `{"User": [...]}`)
    pub fn key(self) -> Option<&'static str> {
        match self {
            Tmt::None | Tmt::Custom => None,
            Tmt::Tmt0 => Some("Tmt0"),
            Tmt::Tmt2 => Some("Tmt2"),
            Tmt::Tmt6 => Some("Tmt6"),
            Tmt::Tmt10 => Some("Tmt10"),
            Tmt::Tmt11 => Some("Tmt11"),
            Tmt::Tmt16 => Some("Tmt16"),
            Tmt::Tmt18 => Some("Tmt18"),
            Tmt::Tmt35 => Some("Tmt35"),
            Tmt::IodoTmt6 => Some("IodoTmt6"),
            Tmt::Itraq4 => Some("Itraq4"),
            Tmt::Itraq8 => Some("Itraq8"),
            Tmt::Sclip6 => Some("Sclip6"),
            Tmt::Ibt16 => Some("Ibt16"),
            Tmt::DiLeu12 => Some("DiLeu12"),
            Tmt::DiLeu1 => Some("DiLeu1"),
            Tmt::DeAla13 => Some("DeAla13"),
            Tmt::Trp2 => Some("Trp2"),
        }
    }

    /// sage-core's label type (custom: the given masses)
    pub fn isobaric(self, custom: &[f64]) -> Option<sage_core::tmt::Isobaric> {
        match self {
            Tmt::None => None,
            Tmt::Custom => Some(sage_core::tmt::Isobaric::User(custom.iter().map(|&m| m as f32).collect())),
            other => serde_json::from_value(json!(other.key()?)).ok(),
        }
    }

    /// FragPipe's name (`TMT-10`)
    pub fn label(self) -> &'static str {
        match self {
            Tmt::None => "None",
            Tmt::Custom => "custom masses",
            other => other.isobaric(&[]).map_or("?", |i| i.name()),
        }
    }

    /// The channels' names
    pub fn channels(self, custom: &[f64]) -> Vec<String> {
        self.isobaric(custom).map(|i| i.channels()).unwrap_or_default()
    }

    /// Reporter masses are built in (else the settings give them)
    pub fn has_masses(self) -> bool {
        !matches!(self, Tmt::Custom) && self.isobaric(&[]).is_some_and(|i| i.has_masses())
    }
}

/// Which peak of a precursor's MS1 trace is integrated
/// (`quant.lfq_settings.peak_scoring`, sage_core's `PeakScoringStrategy`)
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PeakScoring {
    Hybrid,
    RetentionTime,
    SpectralAngle,
    Intensity,
}

impl PeakScoring {
    pub const ALL: [PeakScoring; 4] =
        [PeakScoring::Hybrid, PeakScoring::RetentionTime, PeakScoring::SpectralAngle, PeakScoring::Intensity];

    /// Name used in the Sage JSON
    pub fn key(self) -> &'static str {
        match self {
            PeakScoring::Hybrid => "Hybrid",
            PeakScoring::RetentionTime => "RetentionTime",
            PeakScoring::SpectralAngle => "SpectralAngle",
            PeakScoring::Intensity => "Intensity",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            PeakScoring::Hybrid => "hybrid (default)",
            PeakScoring::RetentionTime => "retention time",
            PeakScoring::SpectralAngle => "spectral angle",
            PeakScoring::Intensity => "intensity",
        }
    }

    fn from_key(key: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|p| p.key() == key)
    }
}

/// How a run's intensity is taken from the chosen peak
/// (`quant.lfq_settings.integration`, sage_core's `IntegrationStrategy`)
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Integration {
    Sum,
    Apex,
}

impl Integration {
    pub const ALL: [Integration; 2] = [Integration::Sum, Integration::Apex];

    /// Name used in the Sage JSON
    pub fn key(self) -> &'static str {
        match self {
            Integration::Sum => "Sum",
            Integration::Apex => "Apex",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Integration::Sum => "sum over the peak",
            Integration::Apex => "apex",
        }
    }

    fn from_key(key: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|i| i.key() == key)
    }
}

/// Label-free quantification with each run's own peaks (sage.exe's
/// `peak_detection: "features"`): peak detection, match-between-runs,
/// normalization, proteins and tables (`quant.lfq_settings`; the
/// experiment design is the Design tab's, [`crate::design::Design`]).
/// Defaults are sage.exe's; only settings that differ are written.
#[derive(Clone, Debug, PartialEq)]
pub struct Ms1Quant {
    pub detection: sage_core::ms1quant::PeakDetection,
    pub rt_tolerance: f64,
    pub mobility_tolerance: f64,
    pub min_scans: u32,
    pub min_isotopes: u32,
    pub intensity: sage_core::ms1quant::IntensityMode,
    pub mbr: bool,
    pub ion_fdr: f64,
    pub peptide_fdr: f64,
    pub protein_fdr: f64,
    pub mbr_rt_tolerance: f64,
    pub mbr_mobility_tolerance: f64,
    pub top_runs: u32,
    pub min_correlation: f64,
    pub normalize: bool,
    pub maxlfq: bool,
    pub min_ions: u32,
    pub top_n: u32,
    pub min_freq: f64,
    pub min_experiments: u32,
    pub uniqueness: sage_core::ms1quant::Uniqueness,
    pub ibaq: bool,
    pub exclude_mods: String,
    /// Modifications' formulas for isotope envelopes (IonQuant's Formula)
    pub formula: String,
    /// Write lfq_sites.tsv
    pub site_reports: bool,
    pub min_site_probability: f64,
    pub fragpipe_tables: bool,
    pub msstats: bool,
    /// timsTOF runs: raw ion events or the merged MS1 peaks
    pub timstof_ms1: sage_core::ms1quant::TimsMs1,
    /// m/z tolerance (ppm) of raw timsTOF ion events
    pub timstof_ppm: f64,
    /// Labeling: quantify the channels without an identification of their own
    pub requantify: bool,
    /// Labeling: the trace correlation a weaker channel needs with a run's
    /// most intense one (-1: no check)
    pub min_channel_correlation: f64,
}

impl Default for Ms1Quant {
    fn default() -> Self {
        let d = sage_core::lfq::LfqSettings::default();
        Self {
            detection: d.peak_detection,
            rt_tolerance: d.rt_tolerance as f64,
            mobility_tolerance: d.mobility_tolerance as f64,
            min_scans: d.min_scans as u32,
            min_isotopes: d.min_isotopes as u32,
            intensity: d.intensity_mode,
            mbr: d.mbr.enabled,
            ion_fdr: d.mbr.ion_fdr as f64,
            peptide_fdr: d.mbr.peptide_fdr as f64,
            protein_fdr: d.mbr.protein_fdr as f64,
            mbr_rt_tolerance: d.mbr.rt_tolerance as f64,
            mbr_mobility_tolerance: d.mbr.mobility_tolerance as f64,
            top_runs: d.mbr.top_runs as u32,
            min_correlation: d.mbr.min_correlation as f64,
            normalize: d.normalize,
            maxlfq: d.proteins.maxlfq,
            min_ions: d.proteins.min_ions as u32,
            top_n: d.proteins.top_n as u32,
            min_freq: d.proteins.min_freq as f64,
            min_experiments: d.proteins.min_experiments as u32,
            uniqueness: d.proteins.uniqueness,
            ibaq: d.proteins.ibaq,
            exclude_mods: String::new(),
            formula: String::new(),
            site_reports: d.site_reports,
            min_site_probability: d.min_site_probability as f64,
            fragpipe_tables: d.fragpipe_tables,
            msstats: d.msstats,
            timstof_ms1: d.timstof_ms1,
            timstof_ppm: d.timstof_ppm_tolerance as f64,
            requantify: d.requantify,
            min_channel_correlation: d.min_channel_correlation as f64,
        }
    }
}

/// `x` as written to JSON: f32-rounded, as sage.exe reads it
fn f32_json(x: f64) -> Value {
    json!(x as f32)
}

impl Ms1Quant {
    /// FragPipe 24's `LFQ-MBR.workflow` (IonQuant's values; m/z tolerance
    /// 10 ppm, set apart): XNova's defaults, but MaxLFQ from a single shared ion
    pub fn lfq_mbr() -> Self {
        Self { min_ions: 1, ..Self::default() }
    }

    /// Write the settings that differ from sage.exe's defaults into
    /// `lfq_settings`
    fn write(&self, lfq: &mut Map<String, Value>) {
        let d = Self::default();
        let mut put = |key: &str, value: Value, default: Value| {
            if value != default {
                lfq.insert(key.into(), value);
            }
        };
        put("peak_detection", json!(self.detection), json!(d.detection));
        put("rt_tolerance", f32_json(self.rt_tolerance), f32_json(d.rt_tolerance));
        put("mobility_tolerance", f32_json(self.mobility_tolerance), f32_json(d.mobility_tolerance));
        put("min_scans", json!(self.min_scans), json!(d.min_scans));
        put("min_isotopes", json!(self.min_isotopes), json!(d.min_isotopes));
        put("intensity_mode", json!(self.intensity), json!(d.intensity));
        put("normalize", json!(self.normalize), json!(d.normalize));
        put("exclude_mods", json!(self.exclude_mods.trim()), json!(""));
        put("formula", json!(self.formula.trim()), json!(""));
        put("site_reports", json!(self.site_reports), json!(d.site_reports));
        put("min_site_probability", f32_json(self.min_site_probability), f32_json(d.min_site_probability));
        put("fragpipe_tables", json!(self.fragpipe_tables), json!(d.fragpipe_tables));
        put("msstats", json!(self.msstats), json!(d.msstats));
        put("timstof_ms1", json!(self.timstof_ms1), json!(d.timstof_ms1));
        put("timstof_ppm_tolerance", f32_json(self.timstof_ppm), f32_json(d.timstof_ppm));
        put("requantify", json!(self.requantify), json!(d.requantify));
        put("min_channel_correlation", f32_json(self.min_channel_correlation), f32_json(d.min_channel_correlation));
        let mut mbr = Map::new();
        for (key, value, default) in [
            ("enabled", json!(self.mbr), json!(d.mbr)),
            ("ion_fdr", f32_json(self.ion_fdr), f32_json(d.ion_fdr)),
            ("peptide_fdr", f32_json(self.peptide_fdr), f32_json(d.peptide_fdr)),
            ("protein_fdr", f32_json(self.protein_fdr), f32_json(d.protein_fdr)),
            ("rt_tolerance", f32_json(self.mbr_rt_tolerance), f32_json(d.mbr_rt_tolerance)),
            ("mobility_tolerance", f32_json(self.mbr_mobility_tolerance), f32_json(d.mbr_mobility_tolerance)),
            ("top_runs", json!(self.top_runs), json!(d.top_runs)),
            ("min_correlation", f32_json(self.min_correlation), f32_json(d.min_correlation)),
        ] {
            if value != default {
                mbr.insert(key.into(), value);
            }
        }
        if !mbr.is_empty() {
            lfq.insert("mbr".into(), Value::Object(mbr));
        }
        let mut proteins = Map::new();
        for (key, value, default) in [
            ("maxlfq", json!(self.maxlfq), json!(d.maxlfq)),
            ("min_ions", json!(self.min_ions), json!(d.min_ions)),
            ("top_n", json!(self.top_n), json!(d.top_n)),
            ("min_freq", f32_json(self.min_freq), f32_json(d.min_freq)),
            ("min_experiments", json!(self.min_experiments), json!(d.min_experiments)),
            ("uniqueness", json!(self.uniqueness), json!(d.uniqueness)),
            ("ibaq", json!(self.ibaq), json!(d.ibaq)),
        ] {
            if value != default {
                proteins.insert(key.into(), value);
            }
        }
        if !proteins.is_empty() {
            lfq.insert("proteins".into(), Value::Object(proteins));
        }
    }

    /// Read them back (missing: sage.exe's defaults)
    fn read(lfq: Option<&Map<String, Value>>) -> Self {
        let d = Self::default();
        let lv = |k: &str| lfq.and_then(|l| l.get(k));
        let mbr = lv("mbr").and_then(Value::as_object);
        let mv = |k: &str| mbr.and_then(|m| m.get(k));
        let proteins = lv("proteins").and_then(Value::as_object);
        let pv = |k: &str| proteins.and_then(|m| m.get(k));
        Self {
            detection: lv("peak_detection").cloned().and_then(|v| serde_json::from_value(v).ok()).unwrap_or(d.detection),
            rt_tolerance: f64_or(lv("rt_tolerance"), d.rt_tolerance),
            mobility_tolerance: f64_or(lv("mobility_tolerance"), d.mobility_tolerance),
            min_scans: u32_or(lv("min_scans"), d.min_scans),
            min_isotopes: u32_or(lv("min_isotopes"), d.min_isotopes),
            intensity: lv("intensity_mode").cloned().and_then(|v| serde_json::from_value(v).ok()).unwrap_or(d.intensity),
            mbr: bool_or(mv("enabled"), d.mbr),
            ion_fdr: f64_or(mv("ion_fdr"), d.ion_fdr),
            peptide_fdr: f64_or(mv("peptide_fdr"), d.peptide_fdr),
            protein_fdr: f64_or(mv("protein_fdr"), d.protein_fdr),
            mbr_rt_tolerance: f64_or(mv("rt_tolerance"), d.mbr_rt_tolerance),
            mbr_mobility_tolerance: f64_or(mv("mobility_tolerance"), d.mbr_mobility_tolerance),
            top_runs: u32_or(mv("top_runs"), d.top_runs),
            min_correlation: f64_or(mv("min_correlation"), d.min_correlation),
            normalize: bool_or(lv("normalize"), d.normalize),
            maxlfq: bool_or(pv("maxlfq"), d.maxlfq),
            min_ions: u32_or(pv("min_ions"), d.min_ions),
            top_n: u32_or(pv("top_n"), d.top_n),
            min_freq: f64_or(pv("min_freq"), d.min_freq),
            min_experiments: u32_or(pv("min_experiments"), d.min_experiments),
            uniqueness: pv("uniqueness").cloned().and_then(|v| serde_json::from_value(v).ok()).unwrap_or(d.uniqueness),
            ibaq: bool_or(pv("ibaq"), d.ibaq),
            exclude_mods: str_or(lv("exclude_mods"), ""),
            formula: str_or(lv("formula"), ""),
            site_reports: bool_or(lv("site_reports"), d.site_reports),
            min_site_probability: f64_or(lv("min_site_probability"), d.min_site_probability),
            fragpipe_tables: bool_or(lv("fragpipe_tables"), d.fragpipe_tables),
            msstats: bool_or(lv("msstats"), d.msstats),
            timstof_ms1: lv("timstof_ms1").cloned().and_then(|v| serde_json::from_value(v).ok()).unwrap_or(d.timstof_ms1),
            timstof_ppm: f64_or(lv("timstof_ppm_tolerance"), d.timstof_ppm),
            requantify: bool_or(lv("requantify"), d.requantify),
            min_channel_correlation: f64_or(lv("min_channel_correlation"), d.min_channel_correlation).clamp(-1.0, 1.0),
        }
    }
}

/// MS1 labeling (SILAC, dimethyl or other labels; `database.silac`): on, and
/// each channel's labels in IonQuant's notation (FragPipe's Light, Medium and
/// Heavy: `K8.014199;R10.008269`, `Kn28.0313`; [`sage_core::silac::parse_labels`])
#[derive(Clone, Debug, PartialEq)]
pub struct Labeling {
    pub enabled: bool,
    pub light: String,
    pub medium: String,
    pub heavy: String,
    /// Crosslinks between peptides of different channels
    pub mixed: bool,
}

impl Default for Labeling {
    fn default() -> Self {
        let (light, medium, heavy) = LabelPreset::SilacDuplex.labels();
        Labeling { enabled: false, light: light.into(), medium: medium.into(), heavy: heavy.into(), mixed: false }
    }
}

/// Label presets: SILAC duplex and triplex (FragPipe's SILAC3 workflow), and
/// dimethyl labelling (Boersema et al. 2009) on K and the peptide N-terminus
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LabelPreset {
    SilacDuplex,
    SilacTriplex,
    DimethylDuplex,
    DimethylTriplex,
}

impl LabelPreset {
    pub const ALL: [LabelPreset; 4] =
        [LabelPreset::SilacDuplex, LabelPreset::SilacTriplex, LabelPreset::DimethylDuplex, LabelPreset::DimethylTriplex];

    pub fn label(self) -> &'static str {
        match self {
            LabelPreset::SilacDuplex => "SILAC duplex (Lys8, Arg10)",
            LabelPreset::SilacTriplex => "SILAC triplex (Lys4 Arg6, Lys8 Arg10; FragPipe's SILAC3)",
            LabelPreset::DimethylDuplex => "Dimethyl duplex (light, medium)",
            LabelPreset::DimethylTriplex => "Dimethyl triplex (light, medium, heavy)",
        }
    }

    /// (light, medium, heavy) in IonQuant's notation
    pub fn labels(self) -> (&'static str, &'static str, &'static str) {
        match self {
            LabelPreset::SilacDuplex => ("K0;R0", "", "K8.014199;R10.008269"),
            LabelPreset::SilacTriplex => ("K0;R0", "K4.025107;R6.020129", "K8.014199;R10.008269"),
            LabelPreset::DimethylDuplex => ("Kn28.0313", "Kn32.056407", ""),
            LabelPreset::DimethylTriplex => ("Kn28.0313", "Kn32.056407", "Kn36.07567"),
        }
    }
}

impl Labeling {
    /// The labels as sage.exe reads them, checked
    pub fn core(&self) -> Result<sage_core::silac::SilacSettings, String> {
        let s = sage_core::silac::SilacSettings::from_labels(&self.light, &self.medium, &self.heavy, self.mixed)?;
        s.validate()?;
        Ok(s)
    }

    pub fn set(&mut self, preset: LabelPreset) {
        let (light, medium, heavy) = preset.labels();
        self.light = light.into();
        self.medium = medium.into();
        self.heavy = heavy.into();
    }

    /// The preset these labels are, if any (as sage.exe reads them: `K0;R0`
    /// and an empty light are the same)
    pub fn preset(&self) -> Option<LabelPreset> {
        let read = |l: &str, m: &str, h: &str| sage_core::silac::SilacSettings::from_labels(l, m, h, false).ok();
        let mine = read(&self.light, &self.medium, &self.heavy)?;
        LabelPreset::ALL.into_iter().find(|p| {
            let (l, m, h) = p.labels();
            read(l, m, h).as_ref() == Some(&mine)
        })
    }

    /// The light channel's own labels (chemical labelling, e.g. dimethyl):
    /// site (`K`, `^`, `$`) → mass, the sites at 0 left out
    pub fn light_labels(&self) -> std::collections::BTreeMap<String, f32> {
        let mut labels = sage_core::silac::parse_labels(&self.light).unwrap_or_default();
        labels.retain(|_, mass| *mass != 0.0);
        labels
    }

    /// Is `m` a light label, as Sage adds them (a fixed modification)?
    fn is_light_label(&self, m: &Modification) -> bool {
        m.kind == ModKind::Fixed
            && self.light_labels().iter().any(|(site, &mass)| m.target == *site && (m.mass - f64::from(mass)).abs() < 1e-3)
    }

    /// `database.silac`, in IonQuant's notation as typed
    fn json(&self) -> Value {
        let mut out = Map::new();
        for (key, text) in [("light", &self.light), ("medium", &self.medium), ("heavy", &self.heavy)] {
            if !text.trim().is_empty() {
                out.insert(key.into(), json!(text.trim()));
            }
        }
        out.insert("mixed_crosslinks".into(), json!(self.mixed));
        Value::Object(out)
    }

    /// `database.silac` read back: as written in IonQuant's notation, or
    /// XNova's maps and `channels` (as sage.exe reads them)
    fn read(v: Option<&Value>) -> Labeling {
        let d = Labeling::default();
        let Some(silac) = v.and_then(Value::as_object) else { return d };
        let mixed = silac.get("mixed_crosslinks").and_then(Value::as_bool).unwrap_or(false);
        let typed = silac.get("channels").is_none()
            && ["light", "medium", "heavy"].iter().all(|k| silac.get(*k).map_or(true, Value::is_string));
        let text = |k: &str| silac.get(k).and_then(Value::as_str).unwrap_or_default().to_string();
        if typed {
            return Labeling { enabled: true, light: text("light"), medium: text("medium"), heavy: text("heavy"), mixed };
        }
        let Ok(core) = serde_json::from_value::<sage_core::silac::SilacSettings>(Value::Object(silac.clone())) else {
            return Labeling { enabled: true, mixed, ..d };
        };
        let format = |c: &sage_core::silac::SilacChannel| sage_core::silac::format_labels(&c.labels);
        let named = |name: &str| core.channels.iter().find(|c| c.name == name).map(format);
        let (medium, heavy) = match (named("medium"), named("heavy"), &core.channels[..]) {
            (None, None, [heavy]) => (String::new(), format(heavy)),
            (None, None, [medium, heavy, ..]) => (format(medium), format(heavy)),
            (medium, heavy, _) => (medium.unwrap_or_default(), heavy.unwrap_or_default()),
        };
        Labeling { enabled: true, light: sage_core::silac::format_labels(&core.light), medium, heavy, mixed: core.mixed_crosslinks }
    }
}

pub const ION_KINDS: [&str; 7] = ["a", "b", "c", "x", "y", "z", "z_radical"];

/// A protease Sage knows by name (`sage_core::enzyme::protease`)
pub struct Protease {
    pub name: &'static str,
    pub label: &'static str,
    pub cleave_at: &'static str,
    pub restrict: &'static str,
    pub c_terminal: bool,
    pub help: &'static str,
}

pub const PROTEASES: &[Protease] = &[
    Protease { name: "trypsin", label: "Trypsin", cleave_at: "KR", restrict: "P", c_terminal: true,
        help: "Cleaves after K and R, not before P. The standard enzyme for bottom-up proteomics." },
    Protease { name: "trypsin/p", label: "Trypsin/P", cleave_at: "KR", restrict: "", c_terminal: true,
        help: "Cleaves after K and R, also before P." },
    Protease { name: "lys-c", label: "Lys-C", cleave_at: "K", restrict: "P", c_terminal: true,
        help: "Cleaves after K, not before P. Often combined with trypsin for more complete digestion." },
    Protease { name: "lys-n", label: "Lys-N", cleave_at: "K", restrict: "", c_terminal: false,
        help: "Cleaves before K (N-terminal side)." },
    Protease { name: "arg-c", label: "Arg-C", cleave_at: "R", restrict: "P", c_terminal: true,
        help: "Cleaves after R, not before P." },
    Protease { name: "asp-n", label: "Asp-N", cleave_at: "D", restrict: "", c_terminal: false,
        help: "Cleaves before D (N-terminal side). Combined with trypsin for sequential digests, e.g. in XL-MS." },
    Protease { name: "glu-c", label: "Glu-C", cleave_at: "E", restrict: "P", c_terminal: true,
        help: "Cleaves after E, not before P (ammonium bicarbonate buffer). In phosphate buffer it also \
               cuts after D: add a custom rule cleave at D." },
    Protease { name: "chymotrypsin", label: "Chymotrypsin", cleave_at: "FYWL", restrict: "P", c_terminal: true,
        help: "Cleaves after F, Y, W and L, not before P (low specificity)." },
    Protease { name: "chymotrypsin-high", label: "Chymotrypsin (high specificity)", cleave_at: "FYW", restrict: "P", c_terminal: true,
        help: "Cleaves after F, Y and W only, not before P." },
    Protease { name: "proalanase", label: "ProAlanase", cleave_at: "PA", restrict: "", c_terminal: true,
        help: "Cleaves after P and A. Useful for proline-rich proteins and histones." },
];

/// A hand-written cleavage rule
#[derive(Clone, Debug, PartialEq)]
pub struct EnzymeRule {
    pub cleave_at: String,
    pub restrict: String,
    pub c_terminal: bool,
}

/// Lower-case alphanumerics only, so `Asp-N` matches `aspn`
fn normalize(name: &str) -> String {
    name.chars()
        .filter(char::is_ascii_alphanumeric)
        .collect::<String>()
        .to_ascii_lowercase()
}

/// Sort a rule into a named protease when one matches it exactly
fn classify(rule: EnzymeRule, names: &mut Vec<String>, custom: &mut Vec<EnzymeRule>) {
    let preset = PROTEASES.iter().find(|p| {
        p.cleave_at == rule.cleave_at && p.restrict == rule.restrict && p.c_terminal == rule.c_terminal
    });
    match preset {
        Some(p) if !names.iter().any(|n| n == p.name) => names.push(p.name.into()),
        Some(_) => {}
        None => custom.push(rule),
    }
}

/// `(named proteases, custom rules, non-specific)` from a Sage `enzyme` block
fn parse_enzymes(enzyme: Option<&Map<String, Value>>) -> (Vec<String>, Vec<EnzymeRule>, bool) {
    let (mut names, mut custom) = (Vec::new(), Vec::new());
    let Some(e) = enzyme else {
        // Sage's default enzyme is trypsin
        return (vec!["trypsin".into()], custom, false);
    };
    if let Some(list) = e.get("enzymes").and_then(Value::as_array) {
        for item in list {
            match item {
                Value::String(name) => {
                    if let Some(p) = PROTEASES.iter().find(|p| normalize(p.name) == normalize(name)) {
                        if !names.iter().any(|n| n == p.name) {
                            names.push(p.name.into());
                        }
                    }
                }
                Value::Object(o) => classify(
                    EnzymeRule {
                        cleave_at: str_or(o.get("cleave_at"), ""),
                        restrict: str_or(o.get("restrict"), ""),
                        c_terminal: bool_or(o.get("c_terminal"), true),
                    },
                    &mut names,
                    &mut custom,
                ),
                _ => {}
            }
        }
        return (names, custom, false);
    }
    // Single enzyme, Sage's defaults for missing keys
    let rule = EnzymeRule {
        cleave_at: str_or(e.get("cleave_at"), "KR"),
        restrict: str_or(e.get("restrict"), ""),
        c_terminal: bool_or(e.get("c_terminal"), true),
    };
    if rule.cleave_at.is_empty() {
        return (names, custom, true);
    }
    classify(rule, &mut names, &mut custom);
    (names, custom, false)
}

#[derive(Clone, Debug)]
pub struct Settings {
    // Files
    pub fasta: String,
    /// Two-database crosslink search: crosslinks only between a protein of
    /// Database 1 and one of Database 2; set, they replace `fasta`
    pub database_1: String,
    pub database_2: String,
    pub spectra: Vec<String>,
    pub output_directory: String,

    // Database & enzyme
    pub missed_cleavages: u32,
    pub min_len: u32,
    pub max_len: u32,
    /// Named proteases used together (co-digestion), see [`PROTEASES`]
    pub enzymes: Vec<String>,
    /// Further hand-written cleavage rules
    pub custom_enzymes: Vec<EnzymeRule>,
    /// Non-specific search: every peptide bond
    pub nonspecific: bool,
    pub semi_enzymatic: bool,
    /// `None` lets Sage choose (500 Da, or 350 Da for crosslink searches)
    pub peptide_min_mass: Option<f64>,
    pub peptide_max_mass: f64,
    pub ion_kinds: [bool; 7],
    pub min_ion_index: u32,
    pub max_variable_mods: u32,
    pub max_combinations: Option<u32>,
    pub generate_decoys: bool,
    pub decoy_tag: String,
    pub bucket_size: u32,
    pub prefilter: bool,
    pub prefilter_chunk_size: u32,
    pub prefilter_low_memory: bool,
    /// Also search proteins without their initiator Met (MetAP)
    pub clip_n_term_met: bool,

    // Modifications
    pub mods: Vec<Modification>,
    /// Known modification sites for "library sites" modifications (empty: none)
    pub site_library: String,
    /// With a site_q column: only sites at or below it
    pub site_library_q: f64,

    // Spectra & tolerances
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub precursor_charge: (u8, u8),
    pub override_precursor_charge: bool,
    pub isotope_errors: (i8, i8),
    pub deisotope: bool,
    pub chimera: bool,
    pub wide_window: bool,
    pub min_peaks: u32,
    /// `None` lets Sage choose (150, or 300 for cleavable crosslinkers)
    pub max_peaks: Option<u32>,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: u32,
    pub report_psms: u32,

    // Scoring, quantification & output
    pub openms_score: bool,
    pub predict_rt: bool,
    pub protein_grouping: bool,
    pub protein_grouping_peptide_fdr: f64,
    pub write_pin: bool,
    pub write_report: bool,
    /// `results.annotator.csv` / `crosslinks.annotator.csv` for Annotator
    pub write_annotator: bool,
    /// Search MS2 spectra for diagnostic ions (diagnostic_ions.tsv)
    pub diagnostic_ions: bool,
    /// A custom ion list from a loaded configuration, written back as it was
    pub diagnostic_ions_list: Option<Value>,
    pub annotate_matches: bool,
    pub lfq: bool,
    /// MS1 mass tolerance (ppm) for LFQ
    pub lfq_ppm: f64,
    /// Only peptides / crosslinks at or below this q-value are quantified
    pub lfq_q: f64,
    pub lfq_combine_charges: bool,
    /// Write lfq_long.tsv (one row per precursor and run)
    pub lfq_long_form: bool,
    /// Minimum isotope-envelope spectral angle of an integrated peak
    pub lfq_spectral_angle: f64,
    /// Which peak of a precursor's trace is integrated
    pub lfq_peak_scoring: PeakScoring,
    /// Sum over the peak or its apex
    pub lfq_integration: Integration,
    /// Ion mobility tolerance of the MS1 traces, in percent of 1/K0 (timsTOF)
    pub lfq_mobility_pct: f64,
    /// Each run's own peaks, match-between-runs, proteins (`peak_detection: "features"`)
    pub ms1: Ms1Quant,
    /// The experiment design (Design tab): each run's type, condition,
    /// replicates, fraction, batch and plex (`quant.experiments`)
    pub design: crate::design::Design,
    /// MS1 labelling: the condition label ratios are taken over
    /// (`quant.reference_condition`; empty: the light label's in the first
    /// run)
    pub reference_condition: String,
    pub tmt: Tmt,
    /// Where the reporter ions are read: MS2, MS3 or ZOOM-HR
    pub tmt_level: sage_core::tmt::QuantLevel,
    pub tmt_sn: bool,
    /// TMT-Integrator's settings, the reporter tolerance and masses, the plexes' channels
    pub iso: crate::isobaric::IsoSettings,
    /// MS1 labeling: SILAC, dimethyl and other labels
    pub labels: Labeling,
    /// Proteins uniformly labelled with 15N and/or 13C (accession → label)
    pub labelled_proteins: std::collections::BTreeMap<String, sage_core::labelled::Isotope>,
    /// Also search the labelled proteins unlabelled
    pub include_unlabelled: bool,

    pub crosslink: Crosslink,

    /// timsTOF 1/K0 on timsrust's linear scale instead of the instrument's
    /// calibration (`bruker_config.ion_mobility_scale`)
    pub linear_mobility: bool,
    /// Measure each timsTOF precursor's peak along 1/K0: start, end, FWHM
    /// (`bruker_config.mobility_peaks`, on by default)
    pub mobility_peaks: bool,
    /// Align runs with a straight line (`retention_time_alignment: linear`)
    /// instead of the nonlinear warp
    pub linear_alignment: bool,
    /// Entrapment proteins: accessions containing this tag (empty = off)
    pub entrapment_tag: String,
    /// Localize variable modifications (site probabilities, FLR, sites.tsv)
    pub localization: bool,
    /// Residues used as decoy sites for the false localization rate
    pub localization_decoys: String,
    /// Write spectral libraries (library.tsv, library.spectronaut.xls; with
    /// crosslinks also xlibrary.*)
    pub spectral_library: bool,
    /// Library retention times in iRT (Biognosys iRT kit peptides)
    pub library_irt: bool,
    /// Also peptides of several proteins (`proteotypic: false`)
    pub library_shared: bool,
    /// Other `spectral_library` keys of a loaded file, written back unchanged
    library_extra: Map<String, Value>,

    /// Keys from a loaded file the GUI does not edit, written back unchanged
    extra: Map<String, Value>,
    extra_database: Map<String, Value>,
    extra_enzyme: Map<String, Value>,
    extra_quant: Map<String, Value>,
    extra_lfq: Map<String, Value>,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            fasta: String::new(),
            database_1: String::new(),
            database_2: String::new(),
            spectra: Vec::new(),
            output_directory: String::new(),
            missed_cleavages: 2,
            min_len: 5,
            max_len: 50,
            enzymes: vec!["trypsin".into()],
            custom_enzymes: Vec::new(),
            nonspecific: false,
            semi_enzymatic: false,
            peptide_min_mass: None,
            peptide_max_mass: 5000.0,
            ion_kinds: [false, true, false, false, true, false, false],
            min_ion_index: 2,
            max_variable_mods: 2,
            max_combinations: None,
            generate_decoys: true,
            decoy_tag: "rev_".into(),
            bucket_size: 8192,
            prefilter: false,
            prefilter_chunk_size: 0,
            prefilter_low_memory: true,
            clip_n_term_met: false,
            mods: vec![(&PRESETS[0]).into(), (&PRESETS[2]).into()],
            site_library: String::new(),
            site_library_q: 0.01,
            precursor_tol: Tolerance::ppm(-10.0, 10.0),
            fragment_tol: Tolerance::ppm(-10.0, 10.0),
            precursor_charge: (2, 4),
            override_precursor_charge: false,
            isotope_errors: (0, 0),
            deisotope: true,
            chimera: false,
            wide_window: false,
            min_peaks: 15,
            max_peaks: None,
            max_fragment_charge: None,
            min_matched_peaks: 4,
            report_psms: 1,
            openms_score: false,
            predict_rt: true,
            protein_grouping: true,
            protein_grouping_peptide_fdr: 0.01,
            write_pin: false,
            write_report: true,
            write_annotator: false,
            diagnostic_ions: false,
            diagnostic_ions_list: None,
            annotate_matches: false,
            lfq: false,
            lfq_ppm: 5.0,
            lfq_q: 0.01,
            lfq_combine_charges: true,
            lfq_long_form: true,
            lfq_spectral_angle: 0.7,
            lfq_peak_scoring: PeakScoring::Hybrid,
            lfq_integration: Integration::Sum,
            lfq_mobility_pct: 1.0,
            ms1: Ms1Quant::default(),
            design: Default::default(),
            reference_condition: String::new(),
            tmt: Tmt::None,
            tmt_level: sage_core::tmt::QuantLevel::Ms3,
            tmt_sn: false,
            iso: Default::default(),
            labels: Labeling::default(),
            labelled_proteins: Default::default(),
            include_unlabelled: true,
            crosslink: Crosslink::default(),
            linear_mobility: false,
            mobility_peaks: true,
            linear_alignment: false,
            entrapment_tag: String::new(),
            localization: false,
            localization_decoys: "A".into(),
            spectral_library: false,
            library_irt: false,
            library_shared: false,
            library_extra: Map::new(),
            extra: Map::new(),
            extra_database: Map::new(),
            extra_enzyme: Map::new(),
            extra_quant: Map::new(),
            extra_lfq: Map::new(),
        }
    }
}

const TOP_KEYS: &[&str] = &[
    "database", "precursor_tol", "fragment_tol", "precursor_charge", "override_precursor_charge",
    "isotope_errors", "deisotope", "chimera", "wide_window", "min_peaks", "max_peaks",
    "max_fragment_charge", "min_matched_peaks", "report_psms", "score_type", "predict_rt",
    "protein_grouping", "protein_grouping_peptide_fdr", "write_pin", "write_report",
    "write_annotator", "annotate_matches", "diagnostic_ions", "retention_time_alignment", "entrapment", "localization", "spectral_library", "quant", "crosslink", "mzml_paths", "output_directory",
];
const DATABASE_KEYS: &[&str] = &[
    "fasta", "enzyme", "peptide_min_mass", "peptide_max_mass", "ion_kinds", "min_ion_index",
    "static_mods", "variable_mods", "max_variable_mods", "max_combinations", "generate_decoys",
    "decoy_tag", "bucket_size", "prefilter", "prefilter_chunk_size", "prefilter_low_memory", "silac",
    "labelled_proteins", "crosslink_databases", "clip_n_term_met", "site_library",
];
const ENZYME_KEYS: &[&str] = &[
    "missed_cleavages", "min_len", "max_len", "cleave_at", "restrict", "c_terminal", "enzymes",
    "semi_enzymatic",
];
const QUANT_KEYS: &[&str] = &["lfq", "tmt", "tmt_settings", "lfq_settings", "experiments", "reference_condition"];
const LFQ_KEYS: &[&str] = &[
    "ppm_tolerance",
    "peptide_q_value",
    "combine_charge_states",
    "spectral_angle",
    "long_form",
    "peak_scoring",
    "integration",
    "mobility_pct_tolerance",
    "peak_detection",
    "rt_tolerance",
    "mobility_tolerance",
    "min_scans",
    "min_isotopes",
    "intensity_mode",
    "mbr",
    "normalize",
    "proteins",
    "exclude_mods",
    "formula",
    // written from the search's modifications each time, never kept
    "unimod_formulas",
    "site_reports",
    "min_site_probability",
    "fragpipe_tables",
    "msstats",
    "timstof_ms1",
    "timstof_ppm_tolerance",
    "requantify",
    "min_channel_correlation",
];

/// The search modifications' Unimod formulas, in IonQuant's notation
/// (`O;HO(3)P`), for label-free quantification's isotope envelopes: each
/// modification named by a Unimod accession, once
pub fn unimod_formulas(mods: &[Modification]) -> String {
    let mut out: Vec<String> = Vec::new();
    for m in mods {
        if !m.name.trim().to_ascii_uppercase().starts_with("UNIMOD") {
            continue;
        }
        let Some(entry) = crate::unimod::parse_accession(&m.name).and_then(|a| crate::unimod::bundled().get(&a)) else {
            continue;
        };
        let Ok(formula) = sage_core::formula::Formula::parse(&entry.composition) else { continue };
        let text = formula.to_string();
        if !text.is_empty() && !out.contains(&text) {
            out.push(text);
        }
    }
    out.join(";")
}

impl Settings {
    /// Two-database crosslink search: Database 1 or 2 set (they replace the
    /// FASTA file)
    pub fn two_databases(&self) -> bool {
        !self.database_1.trim().is_empty() || !self.database_2.trim().is_empty()
    }

    /// The FASTA files searched (set ones only): the FASTA file, or Database
    /// 1 and 2
    pub fn fasta_files(&self) -> Vec<&str> {
        let files = if self.two_databases() {
            vec![self.database_1.trim(), self.database_2.trim()]
        } else {
            vec![self.fasta.trim()]
        };
        files.into_iter().filter(|f| !f.is_empty()).collect()
    }
}

/// The proteins of a FASTA file: accession (the header's first word, as Sage
/// names it) and the rest of the header; `None` if it cannot be read
pub fn fasta_proteins(path: &str) -> Option<Vec<(String, String)>> {
    let text = std::fs::read_to_string(path).ok()?;
    Some(
        text.lines()
            .filter_map(|l| l.strip_prefix('>'))
            .map(|header| {
                let (accession, rest) = header.trim().split_once(char::is_whitespace).unwrap_or((header.trim(), ""));
                // UniProt: the name, up to `OS=`
                let name = rest[..rest.find(" OS=").unwrap_or(rest.len())].trim();
                (accession.to_string(), name.to_string())
            })
            .collect(),
    )
}

fn fasta_accessions(path: &str) -> Option<Vec<String>> {
    Some(fasta_proteins(path)?.into_iter().map(|(a, _)| a).collect())
}

fn f64_or(v: Option<&Value>, default: f64) -> f64 {
    v.and_then(Value::as_f64).unwrap_or(default)
}

fn u32_or(v: Option<&Value>, default: u32) -> u32 {
    v.and_then(Value::as_u64).map(|x| x as u32).unwrap_or(default)
}

fn bool_or(v: Option<&Value>, default: bool) -> bool {
    v.and_then(Value::as_bool).unwrap_or(default)
}

fn str_or(v: Option<&Value>, default: &str) -> String {
    v.and_then(Value::as_str).unwrap_or(default).to_string()
}

fn pair<T: TryFrom<i64>>(v: Option<&Value>, default: (T, T)) -> (T, T) {
    let get = |i: usize| {
        v.and_then(|v| v.get(i))
            .and_then(Value::as_i64)
            .and_then(|x| T::try_from(x).ok())
    };
    match (get(0), get(1)) {
        (Some(a), Some(b)) => (a, b),
        _ => default,
    }
}

/// Keys of `obj` that are not in `known`
fn unknown_keys(obj: Option<&Map<String, Value>>, known: &[&str]) -> Map<String, Value> {
    obj.map(|o| {
        o.iter()
            .filter(|(k, _)| !known.contains(&k.as_str()))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect()
    })
    .unwrap_or_default()
}

/// Warning shown while the multivalent crosslink search is on
pub fn multivalent_warning(valency: u8) -> String {
    format!(
        "Multivalent crosslinks (up to {valency} linkers per species): the search space is very large. \
         Every combination of up to {} peptides and every arrangement of their links is scored, so \
         searches take far longer and use more memory. Only recommended with a small protein subset \
         (a purified complex of a few dozen proteins), not a proteome.",
        valency + 1
    )
}

/// Parse a comma separated list of numbers
pub fn parse_list(s: &str) -> Result<Vec<f64>, String> {
    s.split(',')
        .map(str::trim)
        .filter(|x| !x.is_empty())
        .map(|x| x.parse::<f64>().map_err(|_| format!("`{x}` is not a number")))
        .collect()
}

fn mod_entry(m: &Modification) -> Value {
    let mut e = Map::new();
    e.insert("mass".into(), json!(m.mass));
    if m.kind == ModKind::Variable && m.max_count > 0 {
        e.insert("max_count".into(), json!(m.max_count));
    }
    if !m.name.trim().is_empty() {
        e.insert("name".into(), json!(m.name.trim()));
    }
    if m.position != SitePosition::Anywhere {
        e.insert("position".into(), serde_json::to_value(m.position).unwrap_or_default());
    }
    if !m.motif.trim().is_empty() {
        e.insert("motif".into(), json!(m.motif.trim()));
    }
    if let Ok(losses) = parse_losses(&m.losses) {
        if !losses.is_empty() {
            e.insert("neutral_losses".into(), json!(losses));
        }
    }
    if m.kind == ModKind::Variable {
        match m.search {
            ModSearch::Indexed => {}
            ModSearch::Library => {
                e.insert("site_mode".into(), json!("library"));
            }
            ModSearch::Offset => {
                e.insert("search_mode".into(), json!("mass_offset"));
            }
        }
    }
    if e.len() == 1 {
        json!(m.mass)
    } else {
        Value::Object(e)
    }
}

fn parse_mod_entry(target: &str, v: &Value, kind: ModKind) -> Option<Modification> {
    let (mass, name, max_count) = match v {
        Value::Number(n) => (n.as_f64()?, String::new(), 0),
        Value::Object(o) => (
            o.get("mass")?.as_f64()?,
            str_or(o.get("name"), ""),
            u32_or(o.get("max_count"), 0),
        ),
        _ => return None,
    };
    let field = |k: &str| v.as_object().and_then(|o| o.get(k));
    Some(Modification {
        target: target.into(),
        mass,
        name,
        kind,
        max_count,
        position: field("position").and_then(|p| serde_json::from_value(p.clone()).ok()).unwrap_or_default(),
        motif: str_or(field("motif"), ""),
        losses: field("neutral_losses")
            .and_then(Value::as_array)
            .map(|l| l.iter().filter_map(Value::as_f64).map(|x| x.to_string()).collect::<Vec<_>>().join(", "))
            .unwrap_or_default(),
        search: if field("search_mode").and_then(Value::as_str) == Some("mass_offset") {
            ModSearch::Offset
        } else if field("site_mode").and_then(Value::as_str) == Some("library") {
            ModSearch::Library
        } else {
            ModSearch::Indexed
        },
    })
}

/// A configuration key's modifications: named and rule keys
/// (`internal_residue:K`, `motif:N-{P}-[ST]`) become a target with the rule
fn mods_of_key(key: &str, v: &Value, kind: ModKind) -> Vec<Modification> {
    let Some(m) = parse_mod_entry(key, v, kind) else { return Vec::new() };
    match sage_core::site_rules::parse_site_key(key) {
        Ok(sites) => sites
            .into_iter()
            .map(|(specificity, rule)| {
                let mut m = m.clone();
                m.target = specificity.to_string();
                if !rule.position.is_anywhere() {
                    m.position = rule.position;
                }
                if let Some(motif) = rule.motif {
                    m.motif = motif.pattern().to_string();
                }
                m
            })
            .collect(),
        // kept as written; check() reports it
        Err(_) => vec![m],
    }
}

impl Settings {
    pub fn is_thermo_raw(path: &str) -> bool {
        path.to_ascii_lowercase().ends_with(".raw") && std::path::Path::new(path).is_file()
    }

    /// Build the Sage JSON configuration. `spectra` replaces the file list
    /// (used to substitute converted mzML files for Thermo .raw files).
    pub fn to_json(&self, spectra: &[String]) -> Value {
        let mut enzyme = self.extra_enzyme.clone();
        enzyme.insert("missed_cleavages".into(), json!(self.missed_cleavages));
        enzyme.insert("min_len".into(), json!(self.min_len));
        enzyme.insert("max_len".into(), json!(self.max_len));
        match (self.nonspecific, &self.enzymes[..], &self.custom_enzymes[..]) {
            (true, _, _) => {
                enzyme.insert("cleave_at".into(), json!(""));
            }
            // A single hand-written rule keeps the classic form, which also
            // allows `$` (no cleavage)
            (false, [], [rule]) => {
                enzyme.insert("cleave_at".into(), json!(rule.cleave_at));
                enzyme.insert("restrict".into(), json!(rule.restrict));
                enzyme.insert("c_terminal".into(), json!(rule.c_terminal));
            }
            (false, names, rules) => {
                let list = names
                    .iter()
                    .map(|n| json!(n))
                    .chain(rules.iter().map(|r| {
                        json!({
                            "cleave_at": r.cleave_at,
                            "restrict": r.restrict,
                            "c_terminal": r.c_terminal,
                        })
                    }))
                    .collect::<Vec<_>>();
                enzyme.insert("enzymes".into(), Value::Array(list));
            }
        }
        enzyme.insert("semi_enzymatic".into(), json!(self.semi_enzymatic));

        let mut static_mods = Map::new();
        let mut variable_mods = Map::new();
        for m in &self.mods {
            match m.kind {
                ModKind::Fixed => {
                    static_mods.insert(m.target.clone(), mod_entry(m));
                }
                ModKind::Variable => {
                    let list = variable_mods
                        .entry(m.target.clone())
                        .or_insert_with(|| json!([]));
                    list.as_array_mut().unwrap().push(mod_entry(m));
                }
            }
        }

        let ion_kinds: Vec<&str> = ION_KINDS
            .iter()
            .zip(self.ion_kinds)
            .filter(|(_, on)| *on)
            .map(|(k, _)| *k)
            .collect();

        let mut db = self.extra_database.clone();
        // two crosslink databases replace the FASTA file
        if self.two_databases() {
            db.insert(
                "crosslink_databases".into(),
                json!({"database_1": self.database_1.trim(), "database_2": self.database_2.trim()}),
            );
        } else {
            db.insert("fasta".into(), json!(self.fasta));
        }
        db.insert("enzyme".into(), Value::Object(enzyme));
        if let Some(mass) = self.peptide_min_mass {
            db.insert("peptide_min_mass".into(), json!(mass));
        }
        db.insert("peptide_max_mass".into(), json!(self.peptide_max_mass));
        db.insert("ion_kinds".into(), json!(ion_kinds));
        db.insert("min_ion_index".into(), json!(self.min_ion_index));
        db.insert("static_mods".into(), Value::Object(static_mods));
        db.insert("variable_mods".into(), Value::Object(variable_mods));
        db.insert("max_variable_mods".into(), json!(self.max_variable_mods));
        if let Some(n) = self.max_combinations {
            db.insert("max_combinations".into(), json!(n));
        }
        db.insert("generate_decoys".into(), json!(self.generate_decoys));
        // only when on (off is Sage's default), so configs still run in an older sage.exe
        if self.clip_n_term_met {
            db.insert("clip_n_term_met".into(), json!(true));
        }
        if !self.site_library.trim().is_empty() {
            db.insert(
                "site_library".into(),
                json!({"path": self.site_library.trim(), "max_q": self.site_library_q}),
            );
        }
        db.insert("decoy_tag".into(), json!(self.decoy_tag));
        db.insert("bucket_size".into(), json!(self.bucket_size));
        db.insert("prefilter".into(), json!(self.prefilter));
        if self.prefilter {
            db.insert("prefilter_chunk_size".into(), json!(self.prefilter_chunk_size));
            db.insert("prefilter_low_memory".into(), json!(self.prefilter_low_memory));
        }
        if let Some(silac) = self.silac_json() {
            db.insert("silac".into(), silac);
        }
        if !self.labelled_proteins.is_empty() {
            let labelled = sage_core::labelled::LabelledProteins {
                proteins: self.labelled_proteins.clone(),
                include_unlabelled: self.include_unlabelled,
            };
            db.insert("labelled_proteins".into(), serde_json::to_value(labelled).unwrap_or_default());
        }

        let mut quant = self.extra_quant.clone();
        quant.insert("lfq".into(), json!(self.lfq));
        let mut lfq = self.extra_lfq.clone();
        lfq.insert("ppm_tolerance".into(), json!(self.lfq_ppm));
        lfq.insert("peptide_q_value".into(), json!(self.lfq_q));
        lfq.insert("combine_charge_states".into(), json!(self.lfq_combine_charges));
        lfq.insert("spectral_angle".into(), json!(self.lfq_spectral_angle));
        // on by default in sage.exe: written only when off
        if !self.lfq_long_form {
            lfq.insert("long_form".into(), json!(false));
        }
        // sage.exe's defaults (Hybrid, Sum, 1%): written only when changed
        if self.lfq_peak_scoring != PeakScoring::Hybrid {
            lfq.insert("peak_scoring".into(), json!(self.lfq_peak_scoring.key()));
        }
        if self.lfq_integration != Integration::Sum {
            lfq.insert("integration".into(), json!(self.lfq_integration.key()));
        }
        if (self.lfq_mobility_pct - 1.0).abs() > 1e-9 {
            lfq.insert("mobility_pct_tolerance".into(), json!(self.lfq_mobility_pct));
        }
        self.ms1.write(&mut lfq);
        // the experiment design: the Files tab's runs, then any other run it names
        let files: Vec<String> = self.spectra.iter().map(|p| crate::design::file_name(p).to_string()).collect();
        let design = self.design.to_json(&files, self.tmt != Tmt::None);
        if !design.is_empty() {
            quant.insert("experiments".into(), Value::Array(design));
        }
        if !self.reference_condition.trim().is_empty() {
            quant.insert("reference_condition".into(), json!(self.reference_condition.trim()));
        }
        // each run's own peaks: the modifications' isotope envelopes from Unimod
        if self.lfq && self.ms1.detection == sage_core::ms1quant::PeakDetection::Features {
            let formulas = unimod_formulas(&self.mods);
            if !formulas.is_empty() {
                lfq.insert("unimod_formulas".into(), json!(formulas));
            }
        }
        quant.insert("lfq_settings".into(), Value::Object(lfq));
        if self.tmt != Tmt::None {
            match self.tmt.key() {
                Some(tmt) => quant.insert("tmt".into(), json!(tmt)),
                None => quant.insert("tmt".into(), json!({ "User": self.iso.reporter_mz })),
            };
            use sage_core::tmt::QuantLevel;
            let level = if self.tmt_level == QuantLevel::Ms3 { 3 } else { 2 };
            let mut tmt = Map::new();
            tmt.insert("level".into(), json!(level));
            if self.tmt_level == QuantLevel::ZoomHr {
                tmt.insert("quant_level".into(), json!("ZoomHr"));
            }
            tmt.insert("sn".into(), json!(self.tmt_sn));
            // custom masses are the label type itself
            let mut iso = self.iso.clone();
            if self.tmt == Tmt::Custom || self.tmt.has_masses() {
                iso.reporter_mz.clear();
            }
            iso.write(&mut tmt);
            quant.insert("tmt_settings".into(), Value::Object(tmt));
        }

        let mut top = self.extra.clone();
        // the keys of bruker_config the GUI edits; the rest stays as loaded
        let bruker = top.entry("bruker_config").or_insert_with(|| json!({}));
        if let Some(bruker) = bruker.as_object_mut() {
            if self.linear_mobility {
                bruker.insert("ion_mobility_scale".into(), json!("linear"));
            } else {
                bruker.remove("ion_mobility_scale");
            }
            // on is the default: written only when off
            if self.mobility_peaks {
                bruker.remove("mobility_peaks");
            } else {
                bruker.insert("mobility_peaks".into(), json!(false));
            }
        }
        if top.get("bruker_config").and_then(Value::as_object).is_some_and(|b| b.is_empty()) {
            top.remove("bruker_config");
        }
        top.insert("database".into(), Value::Object(db));
        top.insert("precursor_tol".into(), self.precursor_tol.to_json());
        top.insert("fragment_tol".into(), self.fragment_tol.to_json());
        top.insert(
            "precursor_charge".into(),
            json!([self.precursor_charge.0, self.precursor_charge.1]),
        );
        top.insert(
            "override_precursor_charge".into(),
            json!(self.override_precursor_charge),
        );
        top.insert(
            "isotope_errors".into(),
            json!([self.isotope_errors.0, self.isotope_errors.1]),
        );
        top.insert("deisotope".into(), json!(self.deisotope));
        top.insert("chimera".into(), json!(self.chimera));
        top.insert("wide_window".into(), json!(self.wide_window));
        top.insert("min_peaks".into(), json!(self.min_peaks));
        if let Some(n) = self.max_peaks {
            top.insert("max_peaks".into(), json!(n));
        }
        if let Some(z) = self.max_fragment_charge {
            top.insert("max_fragment_charge".into(), json!(z));
        }
        top.insert("min_matched_peaks".into(), json!(self.min_matched_peaks));
        top.insert("report_psms".into(), json!(self.report_psms));
        top.insert(
            "score_type".into(),
            json!(if self.openms_score { "OpenMSHyperScore" } else { "SageHyperScore" }),
        );
        top.insert("predict_rt".into(), json!(self.predict_rt));
        top.insert("protein_grouping".into(), json!(self.protein_grouping));
        top.insert(
            "protein_grouping_peptide_fdr".into(),
            json!(self.protein_grouping_peptide_fdr),
        );
        top.insert("write_pin".into(), json!(self.write_pin));
        top.insert("write_report".into(), json!(self.write_report));
        top.insert("write_annotator".into(), json!(self.write_annotator));
        if self.localization {
            let decoys: String = self.localization_decoys.chars().filter(|c| c.is_ascii_alphabetic()).collect();
            let decoys = if decoys.is_empty() { "A".to_string() } else { decoys.to_ascii_uppercase() };
            top.insert("localization".into(), json!({"decoy_residues": decoys}));
        }
        if !self.entrapment_tag.trim().is_empty() {
            top.insert("entrapment".into(), json!({"tag": self.entrapment_tag.trim()}));
        }
        if self.spectral_library {
            let mut library = self.library_extra.clone();
            if self.library_irt {
                library.insert("irt".into(), json!(true));
            }
            if self.library_shared {
                library.insert("proteotypic".into(), json!(false));
            }
            top.insert("spectral_library".into(), Value::Object(library));
        }
        // only when not the default (nonlinear)
        if self.linear_alignment {
            top.insert("retention_time_alignment".into(), json!("linear"));
        }
        // only when on (off is Sage's default)
        if self.diagnostic_ions {
            top.insert("diagnostic_ions".into(), self.diagnostic_ions_list.clone().unwrap_or(json!(true)));
        }
        top.insert("annotate_matches".into(), json!(self.annotate_matches));
        top.insert("quant".into(), Value::Object(quant));
        if self.crosslink.enabled {
            top.insert("crosslink".into(), self.crosslink.to_json());
        }
        top.insert("mzml_paths".into(), json!(spectra));
        top.insert("output_directory".into(), json!(self.output_directory));
        Value::Object(top)
    }

    /// Read a Sage JSON configuration. Missing keys take Sage's defaults.
    pub fn from_json(v: &Value) -> Result<Self, String> {
        let top = v.as_object().ok_or("the file is not a JSON object")?;
        let db = top.get("database").and_then(Value::as_object);
        let enzyme = db.and_then(|d| d.get("enzyme")).and_then(Value::as_object);
        let quant = top.get("quant").and_then(Value::as_object);
        let d = Settings::default();
        let dbv = |k: &str| db.and_then(|d| d.get(k));
        let ev = |k: &str| enzyme.and_then(|e| e.get(k));
        let lfq_settings = quant.and_then(|q| q.get("lfq_settings")).and_then(Value::as_object);
        let lv = |k: &str| lfq_settings.and_then(|l| l.get(k));
        let labels = Labeling::read(dbv("silac"));
        let labelled: Option<sage_core::labelled::LabelledProteins> =
            dbv("labelled_proteins").and_then(|v| serde_json::from_value(v.clone()).ok());

        let mut mods = Vec::new();
        if let Some(fixed) = dbv("static_mods").and_then(Value::as_object) {
            for (target, entry) in fixed {
                mods.extend(mods_of_key(target, entry, ModKind::Fixed));
            }
        }
        // Sage adds a light label (dimethyl's) as a fixed modification (a
        // search's own configuration lists it): it is part of the labels
        if labels.enabled {
            mods.retain(|m| !labels.is_light_label(m));
        }
        if let Some(var) = dbv("variable_mods").and_then(Value::as_object) {
            for (target, entries) in var {
                match entries {
                    Value::Array(list) => mods.extend(
                        list.iter()
                            .flat_map(|e| mods_of_key(target, e, ModKind::Variable)),
                    ),
                    e => mods.extend(mods_of_key(target, e, ModKind::Variable)),
                }
            }
        }

        let mut ion_kinds = d.ion_kinds;
        if let Some(kinds) = dbv("ion_kinds").and_then(Value::as_array) {
            ion_kinds = [false; 7];
            for k in kinds.iter().filter_map(Value::as_str) {
                if let Some(i) = ION_KINDS.iter().position(|x| *x == k) {
                    ion_kinds[i] = true;
                }
            }
        }

        let (enzymes, custom_enzymes, nonspecific) = parse_enzymes(enzyme);

        let tmt_value = quant.and_then(|q| q.get("tmt"));
        // custom reporter masses: `{"User": [...]}`
        let user_masses: Option<Vec<f64>> =
            tmt_value.and_then(|t| t.get("User")).and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_f64).collect());
        let tmt = match &user_masses {
            Some(_) => Tmt::Custom,
            None => tmt_value
                .and_then(|t| serde_json::from_value::<sage_core::tmt::Isobaric>(t.clone()).ok())
                .and_then(|i| Tmt::ALL.iter().find(|x| x.isobaric(&[]).as_ref() == Some(&i)).copied())
                .unwrap_or(Tmt::None),
        };
        let tmt_settings = quant
            .and_then(|q| q.get("tmt_settings"))
            .and_then(Value::as_object);
        let mut iso = crate::isobaric::IsoSettings::read(tmt_settings);
        if let Some(m) = user_masses {
            iso.reporter_mz = m;
        }

        Ok(Settings {
            fasta: str_or(dbv("fasta"), ""),
            database_1: str_or(dbv("crosslink_databases").and_then(|d| d.get("database_1")), ""),
            database_2: str_or(dbv("crosslink_databases").and_then(|d| d.get("database_2")), ""),
            spectra: top
                .get("mzml_paths")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(Value::as_str).map(String::from).collect())
                .unwrap_or_default(),
            output_directory: str_or(top.get("output_directory"), ""),
            missed_cleavages: u32_or(ev("missed_cleavages"), 0),
            min_len: u32_or(ev("min_len"), d.min_len),
            max_len: u32_or(ev("max_len"), d.max_len),
            enzymes,
            custom_enzymes,
            nonspecific,
            semi_enzymatic: bool_or(ev("semi_enzymatic"), d.semi_enzymatic),
            peptide_min_mass: dbv("peptide_min_mass").and_then(Value::as_f64),
            peptide_max_mass: f64_or(dbv("peptide_max_mass"), d.peptide_max_mass),
            ion_kinds,
            min_ion_index: u32_or(dbv("min_ion_index"), d.min_ion_index),
            max_variable_mods: u32_or(dbv("max_variable_mods"), d.max_variable_mods),
            max_combinations: dbv("max_combinations").and_then(Value::as_u64).map(|x| x as u32),
            generate_decoys: bool_or(dbv("generate_decoys"), d.generate_decoys),
            decoy_tag: str_or(dbv("decoy_tag"), &d.decoy_tag),
            bucket_size: u32_or(dbv("bucket_size"), d.bucket_size),
            prefilter: bool_or(dbv("prefilter"), d.prefilter),
            prefilter_chunk_size: u32_or(dbv("prefilter_chunk_size"), d.prefilter_chunk_size),
            prefilter_low_memory: bool_or(dbv("prefilter_low_memory"), d.prefilter_low_memory),
            clip_n_term_met: bool_or(dbv("clip_n_term_met"), d.clip_n_term_met),
            mods,
            site_library: str_or(dbv("site_library").and_then(|l| l.get("path")), ""),
            site_library_q: dbv("site_library")
                .and_then(|l| l.get("max_q"))
                .and_then(Value::as_f64)
                .unwrap_or(d.site_library_q),
            precursor_tol: top
                .get("precursor_tol")
                .and_then(Tolerance::from_json)
                .unwrap_or(d.precursor_tol),
            fragment_tol: top
                .get("fragment_tol")
                .and_then(Tolerance::from_json)
                .unwrap_or(d.fragment_tol),
            precursor_charge: pair(top.get("precursor_charge"), d.precursor_charge),
            override_precursor_charge: bool_or(
                top.get("override_precursor_charge"),
                d.override_precursor_charge,
            ),
            isotope_errors: pair(top.get("isotope_errors"), d.isotope_errors),
            deisotope: bool_or(top.get("deisotope"), d.deisotope),
            chimera: bool_or(top.get("chimera"), d.chimera),
            wide_window: bool_or(top.get("wide_window"), d.wide_window),
            min_peaks: u32_or(top.get("min_peaks"), d.min_peaks),
            max_peaks: top.get("max_peaks").and_then(Value::as_u64).map(|x| x as u32),
            max_fragment_charge: top
                .get("max_fragment_charge")
                .and_then(Value::as_u64)
                .map(|x| x as u8),
            min_matched_peaks: u32_or(top.get("min_matched_peaks"), d.min_matched_peaks),
            report_psms: u32_or(top.get("report_psms"), d.report_psms),
            openms_score: top.get("score_type").and_then(Value::as_str)
                == Some("OpenMSHyperScore"),
            predict_rt: bool_or(top.get("predict_rt"), d.predict_rt),
            protein_grouping: bool_or(top.get("protein_grouping"), d.protein_grouping),
            protein_grouping_peptide_fdr: f64_or(
                top.get("protein_grouping_peptide_fdr"),
                d.protein_grouping_peptide_fdr,
            ),
            write_pin: bool_or(top.get("write_pin"), d.write_pin),
            write_report: bool_or(top.get("write_report"), d.write_report),
            // absent from a file means off, as in Sage
            write_annotator: bool_or(top.get("write_annotator"), false),
            diagnostic_ions: match top.get("diagnostic_ions") {
                Some(Value::Bool(on)) => *on,
                Some(Value::Array(_)) => true,
                _ => false,
            },
            diagnostic_ions_list: top.get("diagnostic_ions").filter(|v| v.is_array()).cloned(),
            annotate_matches: bool_or(top.get("annotate_matches"), d.annotate_matches),
            lfq: bool_or(quant.and_then(|q| q.get("lfq")), false),
            lfq_ppm: f64_or(lv("ppm_tolerance"), d.lfq_ppm),
            lfq_q: f64_or(lv("peptide_q_value"), d.lfq_q),
            lfq_combine_charges: bool_or(lv("combine_charge_states"), d.lfq_combine_charges),
            lfq_long_form: bool_or(lv("long_form"), d.lfq_long_form),
            lfq_spectral_angle: f64_or(lv("spectral_angle"), d.lfq_spectral_angle),
            lfq_peak_scoring: lv("peak_scoring")
                .and_then(Value::as_str)
                .and_then(PeakScoring::from_key)
                .unwrap_or(d.lfq_peak_scoring),
            lfq_integration: lv("integration")
                .and_then(Value::as_str)
                .and_then(Integration::from_key)
                .unwrap_or(d.lfq_integration),
            lfq_mobility_pct: f64_or(lv("mobility_pct_tolerance"), d.lfq_mobility_pct),
            ms1: Ms1Quant::read(lfq_settings),
            design: crate::design::Design::from_json(
                quant.and_then(|q| q.get("experiments")).and_then(Value::as_array).map_or(&[][..], |v| v.as_slice()),
                tmt != Tmt::None,
            ),
            reference_condition: quant
                .and_then(|q| q.get("reference_condition"))
                .and_then(Value::as_str)
                .unwrap_or("")
                .trim()
                .to_string(),
            tmt,
            tmt_level: match (
                tmt_settings.and_then(|t| t.get("quant_level")).and_then(|v| serde_json::from_value::<sage_core::tmt::QuantLevel>(v.clone()).ok()),
                tmt_settings.and_then(|t| t.get("level")).and_then(Value::as_u64),
            ) {
                (Some(level), _) => level,
                (None, Some(level)) => sage_core::tmt::QuantLevel::from_level(level as u8),
                (None, None) => d.tmt_level,
            },
            tmt_sn: bool_or(tmt_settings.and_then(|t| t.get("sn")), d.tmt_sn),
            iso,
            labels,
            labelled_proteins: labelled.as_ref().map(|l| l.proteins.clone()).unwrap_or_default(),
            include_unlabelled: labelled.as_ref().is_none_or(|l| l.include_unlabelled),
            crosslink: top
                .get("crosslink")
                .and_then(Value::as_object)
                .map(Crosslink::from_json)
                .unwrap_or_default(),
            linear_alignment: top.get("retention_time_alignment").and_then(Value::as_str) == Some("linear"),
            localization: top.get("localization").is_some_and(|l| l.is_object()),
            spectral_library: top.get("spectral_library").is_some_and(|l| l.is_object()),
            library_irt: top
                .get("spectral_library")
                .and_then(|l| l.get("irt"))
                .and_then(Value::as_bool)
                .unwrap_or(false),
            library_shared: top
                .get("spectral_library")
                .and_then(|l| l.get("proteotypic"))
                .and_then(Value::as_bool)
                .is_some_and(|proteotypic| !proteotypic),
            library_extra: top
                .get("spectral_library")
                .and_then(Value::as_object)
                .map(|l| {
                    l.iter()
                        .filter(|(k, _)| *k != "irt" && *k != "proteotypic")
                        .map(|(k, v)| (k.clone(), v.clone()))
                        .collect()
                })
                .unwrap_or_default(),
            localization_decoys: top
                .get("localization")
                .and_then(|l| l.get("decoy_residues"))
                .and_then(Value::as_str)
                .unwrap_or("A")
                .to_string(),
            entrapment_tag: top
                .get("entrapment")
                .and_then(|e| e.get("tag"))
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_string(),
            linear_mobility: top
                .get("bruker_config")
                .and_then(|b| b.get("ion_mobility_scale"))
                .and_then(Value::as_str)
                == Some("linear"),
            mobility_peaks: top
                .get("bruker_config")
                .and_then(|b| b.get("mobility_peaks"))
                .and_then(Value::as_bool)
                .unwrap_or(true),
            extra: unknown_keys(Some(top), TOP_KEYS),
            extra_database: unknown_keys(db, DATABASE_KEYS),
            extra_enzyme: unknown_keys(enzyme, ENZYME_KEYS),
            extra_quant: unknown_keys(quant, QUANT_KEYS),
            extra_lfq: unknown_keys(lfq_settings, LFQ_KEYS),
        })
    }

    /// `database.silac`: the labelled channels, `None` when off
    pub fn silac_json(&self) -> Option<Value> {
        self.labels.enabled.then(|| self.labels.json())
    }

    /// Problems that stop a search (`errors`) and ones worth a look (`warnings`)
    pub fn check(&self) -> (Vec<String>, Vec<String>) {
        let mut errors = Vec::new();
        let mut warnings = Vec::new();
        if self.lfq {
            if let Err(e) = sage_core::formula::parse_list(&self.ms1.formula) {
                errors.push(format!("Quantification, Formula: {e}"));
            }
        }
        if !self.labelled_proteins.is_empty() {
            // every labelled protein should be in the FASTA
            let headers: Option<Vec<String>> = self
                .fasta_files()
                .into_iter()
                .map(fasta_accessions)
                .collect::<Option<Vec<_>>>()
                .map(|files| files.concat());
            if let Some(accessions) = headers {
                let missing: Vec<&String> = self
                    .labelled_proteins
                    .keys()
                    .filter(|k| !accessions.iter().any(|a| a == *k || a.split('|').skip(1).any(|p| p == k.as_str())))
                    .collect();
                if !missing.is_empty() {
                    errors.push(format!(
                        "Isotope-labelled proteins not in the FASTA: {}",
                        missing.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", ")
                    ));
                }
            }
            warnings.push(format!(
                "{} protein(s) are searched isotope-labelled{}. Incompletely labelled proteins have a lighter \
                 isotope envelope: allow isotope errors (e.g. -1 to 0) if the instrument picks a lighter peak.",
                self.labelled_proteins.len(),
                if self.include_unlabelled { " and unlabelled" } else { " only (not unlabelled)" }
            ));
        }
        if self.labels.enabled {
            match self.labels.core() {
                Err(e) => {
                    let e = e.strip_prefix("silac: ").or_else(|| e.strip_prefix("silac ")).unwrap_or(&e).to_string();
                    errors.push(format!("Labeling: {e}"));
                }
                Ok(core) => {
                    // a light label (dimethyl's) is added as a fixed modification
                    let clash: Vec<String> = self
                        .mods
                        .iter()
                        .filter(|m| m.kind == ModKind::Fixed && core.light.contains_key(&m.target) && !self.labels.is_light_label(m))
                        .map(|m| m.target.clone())
                        .collect();
                    if !clash.is_empty() {
                        errors.push(format!(
                            "Labeling puts the light label ({}) on {} as a fixed modification: remove the other fixed \
                             modification there.",
                            sage_core::silac::format_labels(&core.light),
                            clash.join(" and ")
                        ));
                    }
                    if self.crosslink.enabled && core.light.contains_key("K") {
                        warnings.push(
                            "Labeling with a light label on K (dimethyl) and crosslinking: every lysine is searched \
                             labelled, so crosslinks through lysine are not found. Chemical labels suit linkers on \
                             other residues."
                                .into(),
                        );
                    }
                    let n = core.channels.len() + 1;
                    warnings.push(format!(
                        "Labeling: every peptide is searched in {n} label states, so the search takes about {n} times \
                         as long. Ratios to light are written to silac.sage.tsv and silac_proteins.sage.tsv{}{}; they \
                         need MS1 spectra.",
                        if self.ms1.fragpipe_tables { ", with FragPipe's label tables" } else { "" },
                        if self.crosslink.enabled {
                            " (crosslinks: crosslinks.silac.tsv and the residue- and protein-pair tables)"
                        } else {
                            ""
                        }
                    ));
                }
            }
        }

        if self.two_databases() {
            for (name, path) in [("Database 1", &self.database_1), ("Database 2", &self.database_2)] {
                if path.trim().is_empty() {
                    errors.push(format!("Two-database crosslink search: select {name} (Files tab), or clear both."));
                } else if !std::path::Path::new(path.trim()).is_file() {
                    errors.push(format!("{name} not found: {}", path.trim()));
                }
            }
            if !self.crosslink.enabled {
                warnings.push(
                    "Database 1 and Database 2 are set but crosslinking is off: they are searched as one FASTA."
                        .into(),
                );
            } else {
                warnings.push(
                    "Two-database crosslink search: only crosslinks between a Database 1 protein and a Database 2 \
                     protein are searched (loop-links and crosslinks within one database are not). Linear \
                     peptides are searched in both."
                        .into(),
                );
            }
            if !self.database_1.trim().is_empty() && self.database_1.trim() == self.database_2.trim() {
                warnings.push(
                    "Database 1 and Database 2 are the same file: every protein is in both, so every crosslink \
                     is searched."
                        .into(),
                );
            }
        } else if self.fasta.trim().is_empty() {
            errors.push("Select a FASTA database (Files tab).".into());
        } else if !std::path::Path::new(&self.fasta).is_file() {
            errors.push(format!("FASTA file not found: {}", self.fasta));
        }
        if self.spectra.is_empty() {
            errors.push("Add at least one spectrum file or Bruker .d folder (Files tab).".into());
        }
        for f in &self.spectra {
            if !std::path::Path::new(f).exists() {
                errors.push(format!("Spectrum file not found: {f}"));
            }
        }
        if self.output_directory.trim().is_empty() {
            errors.push("Select an output folder for the results (Files tab).".into());
        }

        if self.min_len > self.max_len {
            errors.push("Minimum peptide length is larger than the maximum.".into());
        }
        if !self.nonspecific {
            if self.enzymes.is_empty() && self.custom_enzymes.is_empty() {
                errors.push("Select at least one enzyme, or choose a non-specific search (Database tab).".into());
            }
            let single = self.enzymes.is_empty() && self.custom_enzymes.len() == 1;
            for rule in &self.custom_enzymes {
                let no_cleavage = single && rule.cleave_at == "$";
                if !no_cleavage
                    && (rule.cleave_at.is_empty() || !rule.cleave_at.chars().all(|c| VALID_AA.contains(c)))
                {
                    errors.push(format!(
                        "Custom enzyme: `cleave at` must be amino acid letters from {VALID_AA} \
                         (or `$` for no cleavage, as the only enzyme), got `{}`.",
                        rule.cleave_at
                    ));
                }
                if !rule.restrict.chars().all(|c| VALID_AA.contains(c)) {
                    errors.push(format!("Custom enzyme: `restrict` may only contain {VALID_AA}."));
                }
            }
        }
        if !self.ion_kinds.iter().any(|x| *x) {
            errors.push("Select at least one fragment ion type.".into());
        }

        let variable = |search: ModSearch| -> Vec<&Modification> {
            self.mods.iter().filter(|m| m.kind == ModKind::Variable && m.search == search).collect()
        };
        let (offsets, library_mods) = (variable(ModSearch::Offset), variable(ModSearch::Library));
        let library = self.site_library.trim();
        if !library_mods.is_empty() && library.is_empty() {
            errors.push("Modifications searched at library sites need a site library (Modifications tab).".into());
        }
        if !library.is_empty() {
            if sage_cloudpath::try_parse_url(library).is_none_or(|u| u.scheme() == "file")
                && !std::path::Path::new(library).is_file()
            {
                errors.push(format!("Site library not found: {library}"));
            }
            if library_mods.is_empty() {
                warnings.push(
                    "A site library is set, but no variable modification is searched at library sites: it is not used."
                        .into(),
                );
            }
        }
        if !library_mods.is_empty() && !self.generate_decoys {
            errors.push(
                "Library sites need generated decoys (Database & enzyme tab): decoys must carry their targets' sites."
                    .into(),
            );
        }
        if !offsets.is_empty() {
            if self.crosslink.enabled {
                errors.push("Mass offsets are for linear searches: turn crosslinking off, or search the modification indexed.".into());
            }
            if self.labels.enabled || !self.labelled_proteins.is_empty() {
                errors.push("Mass offsets cannot be combined with SILAC, dimethyl or labelled proteins.".into());
            }
            for o in &offsets {
                let indexed = self.mods.iter().any(|m| {
                    m.kind == ModKind::Variable
                        && m.search != ModSearch::Offset
                        && (m.mass - o.mass).abs() < 1e-6
                        && m.name.trim() == o.name.trim()
                });
                if indexed {
                    errors.push(format!(
                        "{} ({:+}) is both indexed and a mass offset: search it one way.",
                        if o.name.trim().is_empty() { "A modification" } else { o.name.trim() },
                        o.mass
                    ));
                }
            }
        }

        let mut fixed_targets = std::collections::HashSet::new();
        for m in &self.mods {
            if let Err(e) = check_target(&m.target) {
                errors.push(format!("Modification target {e}"));
            }
            if let Some(e) = rule_problem(m) {
                errors.push(format!("Modification {e}"));
            }
            if m.kind == ModKind::Fixed && !fixed_targets.insert(m.target.clone()) {
                errors.push(format!(
                    "Two fixed modifications on `{}`: only one fixed modification per target is allowed.",
                    m.target
                ));
            }
        }

        for (name, tol) in [("Precursor", &self.precursor_tol), ("Fragment", &self.fragment_tol)] {
            if tol.lo > tol.hi {
                errors.push(format!("{name} tolerance: the lower bound is above the upper bound."));
            }
        }
        if self.precursor_charge.0 > self.precursor_charge.1 {
            errors.push("Precursor charge: minimum is above maximum.".into());
        }
        if self.isotope_errors.0 > self.isotope_errors.1 {
            errors.push("Isotope errors: minimum is above maximum.".into());
        }

        if self.crosslink.enabled {
            let xl = &self.crosslink;
            if self.prefilter {
                errors.push("Database prefilter cannot be used with crosslink searches.".into());
            }
            if self.wide_window {
                errors.push("Wide-window (DIA) mode is not supported for crosslink searches.".into());
            }
            if self.missed_cleavages == 0 {
                warnings.push(
                    "Crosslink search with 0 missed cleavages finds no linkable peptides; use 2.".into(),
                );
            }
            if xl.multivalent {
                warnings.push(multivalent_warning(xl.valency));
            }
            // A fixed modification on a reactive residue (typically TMT on K) blocks every link there
            // not an end that takes any residue (SDA's carbene): it would flag
            // carbamidomethyl C in every search
            let reactive = if xl.two_sites {
                [&xl.site1.residues, &xl.site2.residues]
                    .into_iter()
                    .filter(|r| !sage_core::crosslink::takes_any_residue(r))
                    .map(String::as_str)
                    .collect::<String>()
            } else {
                xl.residues.clone()
            };
            let blocked = self
                .mods
                .iter()
                .filter(|m| m.kind == ModKind::Fixed && m.target.len() == 1 && reactive.contains(m.target.as_str()))
                .map(|m| m.target.clone())
                .collect::<Vec<_>>();
            if !blocked.is_empty() {
                warnings.push(format!(
                    "Fixed modification on crosslink-reactive residue {}: those residues can't carry a link. \
                     For TMT applied after crosslinking, make TMT on K a Variable modification \
                     (keep it Fixed on the peptide N-terminus, ^).",
                    blocked.join(", ")
                ));
            }
            if xl.two_sites {
                for (name, site) in [("Site 1", &xl.site1), ("Site 2", &xl.site2)] {
                    if !site.residues.chars().all(|c| VALID_AA.contains(c)) {
                        errors.push(format!("Crosslink {name}: residues must be amino acids from {VALID_AA}."));
                    }
                    if site.residues.is_empty() && !site.protein_nterm && !site.protein_cterm {
                        errors.push(format!("Crosslink {name}: choose residues or a protein terminus."));
                    }
                }
            } else if xl.residues.is_empty() || !xl.residues.chars().all(|c| VALID_AA.contains(c)) {
                errors.push(format!("Crosslink residues must be amino acids from {VALID_AA}."));
            }
            match xl.precursors {
                PrecursorSource::File => {
                    let lists = xl.precursor_list_paths();
                    if lists.is_empty() {
                        errors.push(
                            "Precursors from lists: add the lists, as files or folders (PepPre's \
                             <run>.precursor.tsv, Bullseye's bullseye.pid.ms2)."
                                .into(),
                        );
                    }
                    for p in lists.iter().filter(|p| !std::path::Path::new(p.as_str()).exists()) {
                        errors.push(format!("Precursor list not found: {p}"));
                    }
                }
                // Bruker .d and MGF files keep the instrument's precursor (sage.exe's log says so)
                PrecursorSource::Ms1 | PrecursorSource::Instrument => {}
            }
            if xl.is_cleavable() {
                let mut arms = vec![("", xl.stub_short, xl.stub_long, &xl.stub_alt)];
                if xl.has_second_arm() {
                    arms[0].0 = "arm 1 ";
                    arms.push(("arm 2 ", xl.stub2_short, xl.stub2_long, &xl.stub2_alt));
                }
                for &(arm, short, long, alt) in &arms {
                    if !(short > 0.0 && long > short) {
                        errors.push(format!("Cleavable linker: {arm}stub masses need 0 < short < long."));
                    }
                    match parse_list(alt) {
                        Err(e) => errors.push(format!("Additional {arm}stub masses: {e}")),
                        Ok(alt) if alt.iter().any(|&m| m <= 0.0) => {
                            errors.push(format!("Additional {arm}stub masses must be positive."))
                        }
                        Ok(_) => {}
                    }
                }
                // a cleavage leaves one arm's short stub and the other arm's long stub
                let last = arms.len() - 1;
                for (i, &(arm, short, ..)) in arms.iter().enumerate() {
                    let (other, _, long, _) = arms[last - i];
                    if (short + long - xl.linker_mass()).abs() > 1e-3 {
                        errors.push(format!(
                            "Cleavable linker: {arm}short + {other}long stub ({:.5} Da) must equal the linker mass ({:.5} Da).",
                            short + long,
                            xl.linker_mass()
                        ));
                    }
                }
            }
        }

        (errors, warnings)
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use std::path::PathBuf;

    /// The disulfide preset: cysteines, whatever the fields held, and its own
    /// options only where they differ from Sage's defaults; Sage reads it
    #[test]
    fn disulfide_settings() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Disulfide;
        // fields left from an NHS ester: written as cysteines all the same
        s.crosslink.residues = "KSTY".into();
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["reagent"], json!("disulfide"));
        assert_eq!((&v["crosslink"]["residues"], &v["crosslink"]["protein_nterm"]), (&json!("C"), &json!(false)));
        assert!(v["crosslink"].get("cleaved_disulfide_ions").is_none() && v["crosslink"].get("disulfide_etd").is_none());
        s.crosslink.cleaved_disulfide_ions = true;
        s.crosslink.disulfide_etd = true;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["cleaved_disulfide_ions"], json!(true));
        assert_eq!(v["crosslink"]["disulfide_etd"], json!(true));
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(core.validate().is_ok() && core.is_disulfide() && core.disulfide_etd && core.cleaved_disulfide_ions);
        let back = Settings::from_json(&v).unwrap().crosslink;
        assert_eq!((back.reagent, back.residues.as_str(), back.protein_nterm), (Reagent::Disulfide, "C", false));
        assert!(back.disulfide_etd && back.cleaved_disulfide_ions);
        assert_eq!(Reagent::Disulfide.mass(), Some(-2.01565));
        assert_eq!(Reagent::Disulfide.core(), Some(sage_core::crosslink::Reagent::Disulfide));
        // other reagents write neither option
        let dss = Settings { crosslink: Crosslink { enabled: true, ..Default::default() }, ..Default::default() };
        assert!(dss.to_json(&[])["crosslink"].get("disulfide_etd").is_none());
    }

    /// Peak scoring, integration and the ion mobility tolerance of LFQ: not
    /// written at sage.exe's defaults (configurations stay as they were),
    /// written under sage.exe's names when changed, and read back
    #[test]
    fn lfq_peak_settings() {
        let defaults = Settings::default().to_json(&[]);
        for key in ["peak_scoring", "integration", "mobility_pct_tolerance"] {
            assert!(defaults["quant"]["lfq_settings"].get(key).is_none(), "{key} written at its default");
        }
        let mut s = Settings::default();
        s.lfq_peak_scoring = PeakScoring::SpectralAngle;
        s.lfq_integration = Integration::Apex;
        s.lfq_mobility_pct = 2.5;
        let v = s.to_json(&[]);
        let lfq = &v["quant"]["lfq_settings"];
        assert_eq!((&lfq["peak_scoring"], &lfq["integration"]), (&json!("SpectralAngle"), &json!("Apex")));
        assert_eq!(lfq["mobility_pct_tolerance"], json!(2.5));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.lfq_peak_scoring, back.lfq_integration), (PeakScoring::SpectralAngle, Integration::Apex));
        assert_eq!(back.lfq_mobility_pct, 2.5);
        // each key once: read into its setting, not also kept as an unknown key
        assert_eq!(back.to_json(&[]), v);
        // the names are sage.exe's
        for p in PeakScoring::ALL {
            let core: sage_core::lfq::PeakScoringStrategy = serde_json::from_value(json!(p.key())).unwrap();
            assert_eq!(format!("{core:?}"), p.key());
        }
        for i in Integration::ALL {
            let core: sage_core::lfq::IntegrationStrategy = serde_json::from_value(json!(i.key())).unwrap();
            assert_eq!(format!("{core:?}"), i.key());
        }
        // a configuration with sage.exe's defaults spelt out loads as the defaults
        let mut spelt = defaults.clone();
        spelt["quant"]["lfq_settings"]["peak_scoring"] = json!("Hybrid");
        spelt["quant"]["lfq_settings"]["integration"] = json!("Sum");
        spelt["quant"]["lfq_settings"]["mobility_pct_tolerance"] = json!(1.0);
        assert_eq!(Settings::from_json(&spelt).unwrap().to_json(&[]), defaults);
    }

    /// Label-free quantification's isotope envelopes: the Unimod formulas of
    /// the search's modifications, written each time and never read back
    #[test]
    fn unimod_formulas_follow_the_search_mods() {
        let mut s = Settings::default();
        s.lfq = true;
        s.mods.push((&PRESETS[4]).into());
        s.mods.push((&PRESETS[5]).into());
        s.mods.push(Modification { target: "K".into(), mass: 12.3456, kind: ModKind::Variable, ..Default::default() });
        let v = s.to_json(&[]);
        // carbamidomethyl and oxidation (the defaults), phospho once
        let formulas = v["quant"]["lfq_settings"]["unimod_formulas"].as_str().unwrap();
        assert_eq!(formulas, "C(2)H(3)NO;O;HO(3)P");
        assert_eq!(sage_core::formula::parse_list(formulas).unwrap().len(), 3);
        // written from the modifications each time, never kept
        let back = Settings::from_json(&v).unwrap();
        assert!(!back.extra_lfq.contains_key("unimod_formulas"));
        assert_eq!(back.to_json(&[]), v);
        // XNova 2.5's tracing has no use for them, nor a search without LFQ
        s.ms1.detection = sage_core::ms1quant::PeakDetection::Xnova25;
        assert!(s.to_json(&[])["quant"]["lfq_settings"].get("unimod_formulas").is_none());
        s.ms1.detection = sage_core::ms1quant::PeakDetection::Features;
        s.lfq = false;
        assert!(s.to_json(&[])["quant"]["lfq_settings"].get("unimod_formulas").is_none());
        // a formula that does not parse stops the search
        s.lfq = true;
        s.ms1.formula = "C2H3NO".into();
        assert!(s.check().0.iter().any(|e| e.contains("Formula")));
    }

    /// sage.exe's formulas of common modifications are Unimod's
    #[test]
    fn common_formulas_are_unimods() {
        use sage_core::formula::{Formula, COMMON};
        for (title, text) in COMMON {
            let entry = crate::unimod::bundled()
                .values()
                .find(|e| e.title == title)
                .unwrap_or_else(|| panic!("{title} is not in Unimod"));
            assert_eq!(Formula::parse(&entry.composition).unwrap(), Formula::parse(text).unwrap(), "{title}");
        }
    }

    /// Label-free quantification with each run's own peaks: nothing written
    /// at sage.exe's defaults, changes written as sage.exe reads them (the
    /// nested objects partially), the experiment design under `quant`
    /// The isobaric settings: every label type's key is sage.exe's, custom
    /// masses are `{"User": [...]}`, ZOOM-HR its quant level, and
    /// TMT-Integrator's options read as sage.exe reads them
    #[test]
    fn isobaric_settings_round_trip() {
        use sage_core::tmt::{Isobaric, QuantLevel};
        // each label type as sage.exe names it
        for t in Tmt::ALL.into_iter().filter(|t| !matches!(t, Tmt::None | Tmt::Custom)) {
            let core: Isobaric = serde_json::from_value(json!(t.key().unwrap())).unwrap();
            assert_eq!(Some(core.clone()), t.isobaric(&[]), "{t:?}");
            assert_eq!(t.label(), core.name());
        }
        let mut s = Settings::default();
        s.tmt = Tmt::Tmt35;
        s.tmt_level = QuantLevel::ZoomHr;
        s.iso.reference = sage_core::tmt_integrator::Reference::Sample;
        s.iso.ref_tag = "pool".into();
        s.iso.min_resolution = 45000.0;
        s.iso.group_by = crate::isobaric::GroupBy::Protein;
        s.iso.normalization = crate::isobaric::NormChoice::All;
        let v = s.to_json(&[]);
        assert_eq!(v["quant"]["tmt"], json!("Tmt35"));
        let t = &v["quant"]["tmt_settings"];
        assert_eq!((t["level"].clone(), t["quant_level"].clone()), (json!(2), json!("ZoomHr")));
        assert_eq!((t["reference"].clone(), t["normalization"].clone(), t["group_by"].clone()), (json!("sample"), json!("all"), json!("protein")));
        assert!(t.get("min_probability").is_none(), "defaults are not written");
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.tmt, back.tmt_level), (Tmt::Tmt35, QuantLevel::ZoomHr));
        assert_eq!(back.iso, s.iso);
        // custom masses
        let mut c = Settings::default();
        c.tmt = Tmt::Custom;
        c.iso.reporter_mz = vec![126.1, 127.1];
        let v = c.to_json(&[]);
        assert_eq!(v["quant"]["tmt"], json!({"User": [126.1, 127.1]}));
        assert!(v["quant"]["tmt_settings"].get("reporter_mz").is_none());
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.tmt, back.iso.reporter_mz.clone()), (Tmt::Custom, vec![126.1, 127.1]));
        // a label type without built-in masses carries them in the settings
        let mut d = Settings::default();
        d.tmt = Tmt::DeAla13;
        d.iso.reporter_mz = vec![100.0; 13];
        let v = d.to_json(&[]);
        assert_eq!(v["quant"]["tmt_settings"]["reporter_mz"].as_array().map(Vec::len), Some(13));
        // XNova 2.6's files: level 2 or 3, no other key
        let old = json!({"quant": {"tmt": "Tmt10", "tmt_settings": {"level": 2, "sn": true}}});
        let back = Settings::from_json(&old).unwrap();
        assert_eq!((back.tmt, back.tmt_level, back.tmt_sn), (Tmt::Tmt10, QuantLevel::Ms2, true));
        assert_eq!(back.iso, crate::isobaric::IsoSettings::default());
    }

    #[test]
    fn ms1_quant_settings() {
        let defaults = Settings::default().to_json(&[]);
        let lfq = defaults["quant"]["lfq_settings"].as_object().unwrap();
        for key in [
            "peak_detection",
            "rt_tolerance",
            "mbr",
            "proteins",
            "normalize",
            "fragpipe_tables",
            "msstats",
            "exclude_mods",
            "timstof_ms1",
            "timstof_ppm_tolerance",
            "formula",
            "unimod_formulas",
            "site_reports",
            "min_site_probability",
        ] {
            assert!(!lfq.contains_key(key), "{key} written at its default");
        }
        assert!(defaults["quant"].get("experiments").is_none());

        let mut s = Settings::default();
        s.ms1.detection = sage_core::ms1quant::PeakDetection::Xnova25;
        s.ms1.min_isotopes = 3;
        s.ms1.intensity = sage_core::ms1quant::IntensityMode::Area;
        s.ms1.top_runs = 4;
        s.ms1.min_ions = 3;
        s.ms1.uniqueness = sage_core::ms1quant::Uniqueness::Unique;
        s.ms1.msstats = true;
        s.ms1.exclude_mods = "M15.9949".into();
        s.ms1.timstof_ms1 = sage_core::ms1quant::TimsMs1::Merged;
        s.ms1.timstof_ppm = 20.0;
        s.ms1.formula = " C(2)H(2)O;HO(3)P ".into();
        s.ms1.site_reports = false;
        s.ms1.min_site_probability = 0.9;
        s.spectra = vec!["C:/d/a.raw".into(), "C:/d/b.raw".into()];
        s.design.set_condition(&["a.raw".to_string()], "A");
        let v = s.to_json(&[]);
        let lfq = &v["quant"]["lfq_settings"];
        assert_eq!(lfq["formula"], json!("C(2)H(2)O;HO(3)P"));
        assert_eq!((lfq["site_reports"].clone(), lfq["min_site_probability"].clone()), (json!(false), json!(0.9f32)));
        assert_eq!(lfq["peak_detection"], json!("xnova25"));
        assert_eq!(lfq["intensity_mode"], json!("area"));
        assert_eq!(lfq["mbr"], json!({"top_runs": 4}));
        assert_eq!(lfq["proteins"], json!({"min_ions": 3, "uniqueness": "unique"}));
        assert_eq!(lfq["exclude_mods"], json!("M15.9949"));
        assert_eq!((lfq["timstof_ms1"].clone(), lfq["timstof_ppm_tolerance"].clone()), (json!("merged"), json!(20.0)));
        // a run without an experiment is left out
        assert_eq!(v["quant"]["experiments"], json!([{"file": "a.raw", "experiment": "A", "replicate": 1}]));
        // sage.exe's types read the partial objects, the rest at its defaults
        let mbr: sage_core::ms1quant::MbrSettings = serde_json::from_value(lfq["mbr"].clone()).unwrap();
        assert_eq!((mbr.top_runs, mbr.enabled, mbr.ion_fdr), (4, true, 0.01));
        let proteins: sage_core::ms1quant::ProteinQuantSettings = serde_json::from_value(lfq["proteins"].clone()).unwrap();
        assert_eq!((proteins.min_ions, proteins.maxlfq), (3, true));
        let design: Vec<sage_core::ms1quant::proteins::RunDesign> = serde_json::from_value(v["quant"]["experiments"].clone()).unwrap();
        assert_eq!(design[0].replicate, Some(1));
        // read back: the same settings, written the same way
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.design, s.design);
        assert_eq!(back.to_json(&[]), v);
        // label swaps: each run's labels and the reference condition
        let mut s = s;
        let labels: std::collections::BTreeMap<String, String> =
            [("light".to_string(), "C3b".to_string()), ("heavy".to_string(), "C3".to_string())].into();
        s.design.set_labels(&["b.raw".to_string()], &labels);
        s.reference_condition = "C3".into();
        let v = s.to_json(&[]);
        assert_eq!(v["quant"]["experiments"][1], json!({"file": "b.raw", "labels": {"heavy": "C3", "light": "C3b"}}));
        assert_eq!(v["quant"]["reference_condition"], json!("C3"));
        let design: Vec<sage_core::ms1quant::proteins::RunDesign> = serde_json::from_value(v["quant"]["experiments"].clone()).unwrap();
        assert_eq!(design[1].labels, labels);
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.design.clone(), back.reference_condition.clone()), (s.design.clone(), s.reference_condition.clone()));
        assert_eq!(back.to_json(&[]), v);
    }

    #[test]
    fn mod_targets() {
        for ok in ["C", "M", "^", "^Q", "$", "$K", "[", "[M", "]"] {
            assert!(check_target(ok).is_ok(), "{ok}");
        }
        for bad in ["", "B", "CC", "^QQ", "x", "^1"] {
            assert!(check_target(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn json_round_trip_keeps_settings_and_unknown_keys() {
        let mut s = Settings::default();
        s.mods.push((&PRESETS[4]).into());
        s.mods.last_mut().unwrap().max_count = 2;
        s.max_peaks = Some(250);
        s.fragment_tol = Tolerance { unit: TolUnit::Da, lo: -0.5, hi: 0.5 };
        s.tmt = Tmt::Tmt16;
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Custom;
        s.crosslink.custom_mass = 158.00376;
        s.crosslink.custom_cleavable = true;
        s.crosslink.stub_alt = "85.98264".into();
        s.crosslink.backend = Backend::Reflect;
        s.clip_n_term_met = true;
        let mut v = s.to_json(&["a.mzML".to_string()]);
        v["bruker_config"] = json!({"ms2": {}, "ion_mobility_scale": "linear"});
        v["database"]["enzyme"]["future_key"] = json!(1);

        let back = Settings::from_json(&v).unwrap();
        let v2 = back.to_json(&back.spectra);
        // everything, including keys the GUI does not edit, must survive
        assert_eq!(v, v2);
        assert_eq!(
            v["database"]["variable_mods"]["S"],
            json!([{"mass": 79.966331, "max_count": 2, "name": "UNIMOD:21", "neutral_losses": [97.976896]}])
        );
        assert_eq!(v["database"]["static_mods"]["C"], json!({"mass": 57.021464, "name": "UNIMOD:4"}));
        assert!(v["database"].get("peptide_min_mass").is_none());
        assert_eq!(v["crosslink"]["cleavable"]["alt"], json!([85.98264]));
        assert_eq!(v["database"]["clip_n_term_met"], json!(true));
        assert!(back.linear_mobility, "the linear 1/K0 scale is read");
        let mut linear = Settings::default();
        linear.linear_alignment = true;
        assert_eq!(linear.to_json(&[])["retention_time_alignment"], json!("linear"));
        assert!(Settings::from_json(&linear.to_json(&[])).unwrap().linear_alignment);
        assert!(Settings::default().to_json(&[]).get("retention_time_alignment").is_none());
        // the long-form LFQ table is on unless switched off
        let mut short = Settings::default();
        assert!(short.to_json(&[])["quant"]["lfq_settings"].get("long_form").is_none());
        short.lfq_long_form = false;
        assert_eq!(short.to_json(&[])["quant"]["lfq_settings"]["long_form"], json!(false));
        assert!(!Settings::from_json(&short.to_json(&[])).unwrap().lfq_long_form);
        assert!(Settings::from_json(&Settings::default().to_json(&[])).unwrap().lfq_long_form);

        // localization: off by default, {"decoy_residues": ...} when on
        let mut localized = Settings::default();
        assert!(localized.to_json(&[]).get("localization").is_none());
        localized.localization = true;
        localized.localization_decoys = "al".into();
        assert_eq!(localized.to_json(&[])["localization"], json!({"decoy_residues": "AL"}));
        let reread = Settings::from_json(&localized.to_json(&[])).unwrap();
        assert!(reread.localization && reread.localization_decoys == "AL");
        let core: sage_core::localization::LocalizationSettings =
            serde_json::from_value(localized.to_json(&[])["localization"].clone()).unwrap();
        assert_eq!(core.decoy_residues, "AL");

        // spectral libraries: off by default, {} with the defaults, the options
        // the GUI edits, and other keys of a loaded file kept
        let mut library = Settings::default();
        assert!(library.to_json(&[]).get("spectral_library").is_none());
        library.spectral_library = true;
        assert_eq!(library.to_json(&[])["spectral_library"], json!({}));
        library.library_irt = true;
        library.library_shared = true;
        assert_eq!(library.to_json(&[])["spectral_library"], json!({"irt": true, "proteotypic": false}));
        let mut loaded = library.to_json(&[]);
        loaded["spectral_library"]["max_fragments"] = json!(12);
        let reread = Settings::from_json(&loaded).unwrap();
        assert!(reread.spectral_library && reread.library_irt && reread.library_shared);
        let written = reread.to_json(&[])["spectral_library"].clone();
        assert_eq!(written, json!({"irt": true, "proteotypic": false, "max_fragments": 12}));
        let core: sage_core::spectral_library::LibrarySettings = serde_json::from_value(written).unwrap();
        assert!(core.irt && !core.proteotypic && core.max_fragments == 12);

        let mut entrapment = Settings::default();
        entrapment.entrapment_tag = "ENTRAP_".into();
        assert_eq!(entrapment.to_json(&[])["entrapment"], json!({"tag": "ENTRAP_"}));
        assert_eq!(Settings::from_json(&entrapment.to_json(&[])).unwrap().entrapment_tag, "ENTRAP_");
        assert!(Settings::default().to_json(&[]).get("entrapment").is_none());
        let mut calibrated = back.clone();
        calibrated.linear_mobility = false;
        assert_eq!(calibrated.to_json(&[])["bruker_config"], json!({"ms2": {}}), "the rest of bruker_config stays");
        assert!(Settings::default().to_json(&[]).get("bruker_config").is_none());
        // ion mobility peaks: measured by default (not written), off written and read back
        assert!(back.mobility_peaks && Settings::default().mobility_peaks);
        let mut no_peaks = Settings::default();
        no_peaks.mobility_peaks = false;
        assert_eq!(no_peaks.to_json(&[])["bruker_config"], json!({"mobility_peaks": false}));
        assert!(!Settings::from_json(&no_peaks.to_json(&[])).unwrap().mobility_peaks);
        let mut on_again = Settings::from_json(&no_peaks.to_json(&[])).unwrap();
        on_again.mobility_peaks = true;
        assert!(on_again.to_json(&[]).get("bruker_config").is_none());
        assert!(back.clip_n_term_met);
        // off is Sage's default: not written
        assert!(Settings::default().to_json(&[]).get("database").and_then(|d| d.get("clip_n_term_met")).is_none());
        // diagnostic ions: off by default, true when on, a custom list kept as written
        assert!(Settings::default().to_json(&[]).get("diagnostic_ions").is_none());
        let mut on = Settings::default();
        on.diagnostic_ions = true;
        assert_eq!(on.to_json(&[])["diagnostic_ions"], json!(true));
        let list = json!([{"name": "TMT126", "mz": 126.127726}]);
        let loaded = Settings::from_json(&json!({"diagnostic_ions": list})).unwrap();
        assert!(loaded.diagnostic_ions);
        assert_eq!(loaded.to_json(&[])["diagnostic_ions"], list);
    }

    #[test]
    fn enzymes_and_two_site_chemistry_round_trip() {
        let mut s = Settings::default();
        s.enzymes = vec!["trypsin".into(), "asp-n".into()];
        s.custom_enzymes.push(EnzymeRule { cleave_at: "DE".into(), restrict: "P".into(), c_terminal: true });
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Edc;
        (s.crosslink.site1, s.crosslink.site2) = Reagent::Edc.sites().unwrap();
        s.crosslink.two_sites = true;
        let v = s.to_json(&[]);
        assert_eq!(
            v["database"]["enzyme"]["enzymes"],
            json!(["trypsin", "asp-n", {"cleave_at": "DE", "restrict": "P", "c_terminal": true}])
        );
        assert!(v["database"]["enzyme"].get("cleave_at").is_none());
        assert_eq!(v["crosslink"]["reagent"], json!("edc"));
        assert_eq!(v["crosslink"]["site1"], json!("K["));
        assert_eq!(v["crosslink"]["site2"], json!("DE]"));
        assert!(v["crosslink"].get("residues").is_none());
        assert_eq!(Settings::from_json(&v).unwrap().to_json(&[]), v);

        // a preset reagent alone implies its sites
        let edc = Settings::from_json(&json!({"crosslink": {"reagent": "dmtmm"}})).unwrap();
        assert!(edc.crosslink.two_sites);
        assert_eq!(edc.crosslink.site2.residues, "DE");
    }

    /// Isotope-labelled proteins are written as `database.labelled_proteins`,
    /// read back, accepted by Sage, and checked against the FASTA
    #[test]
    fn labelled_proteins_round_trip_and_are_checked() {
        use sage_core::labelled::{Isotope, LabelledProteins};
        let dir = std::env::temp_dir().join(format!("sage-gui-labelled-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("two.fasta");
        std::fs::write(&fasta, ">sp|P1|ONE_HUMAN One protein OS=Homo sapiens GN=ONE\nMKR\n>sp|P2|TWO_HUMAN Two\nMKR\n").unwrap();
        let mut s = Settings { fasta: fasta.display().to_string(), ..Default::default() };
        assert!(s.to_json(&[])["database"].get("labelled_proteins").is_none(), "none: not written");
        assert_eq!(
            fasta_proteins(&s.fasta).unwrap(),
            vec![("sp|P1|ONE_HUMAN".to_string(), "One protein".to_string()), ("sp|P2|TWO_HUMAN".to_string(), "Two".to_string())]
        );
        s.labelled_proteins.insert("sp|P1|ONE_HUMAN".into(), Isotope::C13N15);
        s.labelled_proteins.insert("P2".into(), Isotope::N15);
        s.include_unlabelled = false;
        let v = s.to_json(&[]);
        assert_eq!(v["database"]["labelled_proteins"]["proteins"]["sp|P1|ONE_HUMAN"], json!("13C15N"));
        assert_eq!(v["database"]["labelled_proteins"]["include_unlabelled"], json!(false));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.labelled_proteins, s.labelled_proteins);
        assert!(!back.include_unlabelled);
        let core: LabelledProteins = serde_json::from_value(v["database"]["labelled_proteins"].clone()).unwrap();
        assert!(core.validate().is_ok());
        // in the FASTA (by accession or a part of it): no error, a warning about the labels
        let (errors, warnings) = s.check();
        assert!(errors.iter().all(|e| !e.contains("labelled")), "{errors:?}");
        assert!(warnings.iter().any(|w| w.contains("2 protein(s) are searched isotope-labelled only")));
        // a protein not in the FASTA is an error
        s.labelled_proteins.insert("P99".into(), Isotope::C13);
        assert!(s.check().0.iter().any(|e| e.contains("not in the FASTA: P99")));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Database 1 and 2 replace the FASTA file in the JSON, are read back,
    /// accepted by Sage, and checked
    #[test]
    fn crosslink_databases_replace_the_fasta() {
        let dir = std::env::temp_dir().join(format!("sage-gui-two-db-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (fasta, one, two) = (dir.join("all.fasta"), dir.join("complex1.fasta"), dir.join("complex2.fasta"));
        std::fs::write(&fasta, ">sp|P9|NINE Nine\nMKR\n").unwrap();
        std::fs::write(&one, ">sp|P1|ONE_HUMAN One OS=Homo sapiens\nMKR\n").unwrap();
        std::fs::write(&two, ">sp|P2|TWO_HUMAN Two OS=Homo sapiens\nMKR\n").unwrap();
        let mut s = Settings { fasta: fasta.display().to_string(), ..Default::default() };
        assert!(!s.two_databases());
        assert_eq!(s.fasta_files(), vec![s.fasta.as_str()]);
        assert!(s.to_json(&[])["database"].get("crosslink_databases").is_none());

        // one database set: the FASTA file is out, and the other is missing
        s.database_1 = one.display().to_string();
        assert!(s.two_databases());
        let v = s.to_json(&[]);
        assert!(v["database"].get("fasta").is_none(), "the FASTA file is excluded");
        assert!(s.check().0.iter().any(|e| e.contains("select Database 2")), "{:?}", s.check().0);

        s.database_2 = two.display().to_string();
        s.crosslink.enabled = true;
        let v = s.to_json(&[]);
        assert!(v["database"].get("fasta").is_none());
        assert_eq!(v["database"]["crosslink_databases"]["database_1"], json!(s.database_1));
        assert_eq!(v["database"]["crosslink_databases"]["database_2"], json!(s.database_2));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.database_1.as_str(), back.database_2.as_str()), (s.database_1.as_str(), s.database_2.as_str()));
        // Sage takes it, without a FASTA file
        let builder: sage_core::database::Builder = serde_json::from_value(v["database"].clone()).unwrap();
        let params = builder.make_parameters().unwrap();
        assert_eq!(params.fasta_files(), vec![s.database_1.as_str(), s.database_2.as_str()]);

        let (errors, warnings) = s.check();
        assert!(errors.iter().all(|e| !e.contains("FASTA") && !e.contains("Database")), "{errors:?}");
        assert!(warnings.iter().any(|w| w.contains("only crosslinks between a Database 1 protein")), "{warnings:?}");
        // the proteins of both, e.g. for isotope labels
        s.labelled_proteins.insert("P2".into(), sage_core::labelled::Isotope::N15);
        assert!(s.check().0.iter().all(|e| !e.contains("not in the FASTA")));
        s.labelled_proteins.insert("P9".into(), sage_core::labelled::Isotope::N15);
        assert!(s.check().0.iter().any(|e| e.contains("not in the FASTA: P9")), "the FASTA file is not searched");
        s.labelled_proteins.clear();

        // crosslinking off: one database, with a warning
        s.crosslink.enabled = false;
        assert!(s.check().1.iter().any(|w| w.contains("crosslinking is off")));
        // cleared: back to the FASTA file
        s.database_1.clear();
        s.database_2.clear();
        assert_eq!(s.to_json(&[])["database"]["fasta"], json!(s.fasta));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Labeling is written as `database.silac` in IonQuant's notation, read
    /// back, accepted by Sage, and checked; XNova's earlier form reads too
    #[test]
    fn labeling_round_trips_and_is_checked() {
        let mut s = Settings::default();
        assert!(s.to_json(&[])["database"].get("silac").is_none(), "off: not written");
        s.labels.enabled = true;
        s.labels.set(LabelPreset::SilacTriplex);
        s.crosslink.enabled = true;
        s.labels.mixed = true;
        let v = s.to_json(&[]);
        let silac = &v["database"]["silac"];
        assert_eq!(silac["light"], json!("K0;R0"));
        assert_eq!(silac["medium"], json!("K4.025107;R6.020129"));
        assert_eq!(silac["heavy"], json!("K8.014199;R10.008269"));
        assert_eq!(silac["mixed_crosslinks"], json!(true));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.labels, s.labels);
        assert_eq!(back.labels.preset(), Some(LabelPreset::SilacTriplex));
        // Sage reads it
        let core: sage_core::silac::SilacSettings = serde_json::from_value(silac.clone()).unwrap();
        assert!(core.validate().is_ok());
        assert_eq!(core.names(), ["light", "medium", "heavy"]);
        let (errors, warnings) = s.check();
        assert!(errors.iter().all(|e| !e.contains("Labeling")), "{errors:?}");
        assert!(warnings.iter().any(|w| w.contains("3 label states") && w.contains("crosslinks.silac.tsv")), "{warnings:?}");
        // notation errors, two identical channels, no channel at all
        s.labels.heavy = "K8.014199;X10".into();
        assert!(s.check().0.iter().any(|e| e.starts_with("Labeling") && e.contains("not a residue")), "{:?}", s.check().0);
        s.labels.heavy = s.labels.medium.clone();
        assert!(s.check().0.iter().any(|e| e.contains("same labels")), "{:?}", s.check().0);
        s.labels.medium.clear();
        s.labels.heavy.clear();
        assert!(s.check().0.iter().any(|e| e.contains("at least one labelled channel")), "{:?}", s.check().0);
        // duplex with heavy lysine only
        s.labels.heavy = "K8.014199".into();
        let v = s.to_json(&[]);
        assert!(v["database"]["silac"].get("medium").is_none());
        assert_eq!(Settings::from_json(&v).unwrap().labels.heavy, "K8.014199");
        // XNova's earlier form (channels of K / R masses) reads as label strings
        let old = json!({"database": {"silac": {"channels": [
            {"name": "medium", "labels": {"K": 4.025107, "R": 6.020129}},
            {"name": "heavy", "labels": {"K": 8.014199, "R": 10.008269}}], "mixed_crosslinks": false}}});
        let back = Settings::from_json(&old).unwrap();
        assert!(back.labels.enabled);
        assert_eq!(
            (back.labels.light.as_str(), back.labels.medium.as_str(), back.labels.heavy.as_str()),
            ("", "K4.025107;R6.020129", "K8.014199;R10.008269")
        );
        assert_eq!(back.labels.preset(), Some(LabelPreset::SilacTriplex));
        let duplex = json!({"database": {"silac": {"channels": [{"name": "heavy", "labels": {"K": 8.014199}}]}}});
        assert_eq!(Settings::from_json(&duplex).unwrap().labels.heavy, "K8.014199");
        // re-quantify: written only when off
        assert!(s.to_json(&[])["quant"]["lfq_settings"].get("requantify").is_none());
        s.ms1.requantify = false;
        let v = s.to_json(&[]);
        assert_eq!(v["quant"]["lfq_settings"]["requantify"], json!(false));
        assert!(!Settings::from_json(&v).unwrap().ms1.requantify);
        // the channel correlation check: written only when not 0
        assert!(v["quant"]["lfq_settings"].get("min_channel_correlation").is_none());
        s.ms1.min_channel_correlation = 0.5;
        let v = s.to_json(&[]);
        assert_eq!(v["quant"]["lfq_settings"]["min_channel_correlation"], json!(0.5));
        assert_eq!(Settings::from_json(&v).unwrap().ms1.min_channel_correlation, 0.5);
    }

    /// Position, motif and neutral losses are written as Sage reads them, and
    /// named / rule keys of a configuration become rows
    #[test]
    fn mass_offsets_and_site_library_round_trip() {
        let mut s = Settings::default();
        s.mods.push(Modification {
            target: "K".into(),
            mass: 176.01433,
            name: "DSSO_OH".into(),
            kind: ModKind::Variable,
            position: SitePosition::NotCTerm,
            losses: "122.00377".into(),
            search: ModSearch::Offset,
            ..Default::default()
        });
        let mut phospho: Modification = PRESETS.iter().find(|p| p.name == "UNIMOD:21" && p.target == "S").unwrap().into();
        phospho.search = ModSearch::Library;
        s.mods.push(phospho);
        let dir = std::env::temp_dir().join(format!("xnova_sites_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sites = dir.join("sites.tsv");
        std::fs::write(&sites, "protein	position	residue	modification
P1	3	S	UNIMOD:21
").unwrap();
        s.site_library = sites.display().to_string();
        s.site_library_q = 0.05;
        let v = s.to_json(&[]);
        let db = &v["database"];
        assert_eq!(db["variable_mods"]["K"][0]["search_mode"], json!("mass_offset"));
        assert_eq!(db["variable_mods"]["S"][0]["site_mode"], json!("library"));
        assert_eq!(db["site_library"], json!({"path": s.site_library, "max_q": 0.05}));
        // Sage reads it
        let builder: sage_core::database::Builder = serde_json::from_value(json!({
            "fasta": "x",
            "variable_mods": db["variable_mods"].clone(),
            "site_library": db["site_library"].clone(),
        }))
        .unwrap();
        let params = builder.make_parameters().unwrap();
        assert_eq!(params.modifications.offset_mods.len(), 1);
        assert!(params.modifications.has_library_mods());
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.mods.iter().find(|m| m.target == "K").unwrap().search, ModSearch::Offset);
        assert_eq!(back.mods.iter().find(|m| m.target == "S").unwrap().search, ModSearch::Library);
        assert_eq!((back.site_library.as_str(), back.site_library_q), (s.site_library.as_str(), 0.05));
        assert!(back.to_json(&[])["database"].get("site_library").is_some());
        let errors = s.check().0;
        assert!(!errors.iter().any(|e| e.contains("offset") || e.contains("library") || e.contains("Site library")), "{errors:?}");

        // checked
        let mut bad = s.clone();
        bad.site_library.clear();
        bad.crosslink.enabled = true;
        bad.mods.push(Modification { target: "K".into(), mass: 176.01433, name: "DSSO_OH".into(), kind: ModKind::Variable, ..Default::default() });
        bad.mods.push(Modification { target: "^".into(), mass: 42.0106, kind: ModKind::Variable, search: ModSearch::Library, ..Default::default() });
        bad.mods.push(Modification { target: "N".into(), mass: 1.0, kind: ModKind::Variable, motif: "N-x-[ST]".into(), search: ModSearch::Offset, ..Default::default() });
        let errors = bad.check().0;
        for needle in ["need a site library", "linear searches", "both indexed and a mass offset", "library sites need a single residue", "cannot have a motif"] {
            assert!(errors.iter().any(|e| e.contains(needle)), "{needle}: {errors:?}");
        }
        // a fixed modification is always indexed
        let mut fixed = Modification { target: "C".into(), mass: 57.021464, kind: ModKind::Fixed, search: ModSearch::Offset, ..Default::default() };
        assert!(mod_entry(&fixed).is_number());
        fixed.kind = ModKind::Variable;
        assert_eq!(mod_entry(&fixed)["search_mode"], json!("mass_offset"));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn modification_rules_round_trip() {
        let mut s = Settings::default();
        s.mods.push(Modification {
            target: "N".into(),
            mass: 0.984016,
            name: "UNIMOD:7".into(),
            kind: ModKind::Variable,
            motif: "N-{P}-[ST]".into(),
            ..Default::default()
        });
        s.mods.push(Modification {
            target: "K".into(),
            mass: 114.042927,
            name: "UNIMOD:121".into(),
            kind: ModKind::Variable,
            position: SitePosition::NotCTerm,
            ..Default::default()
        });
        s.mods.push(PRESETS.iter().find(|p| p.name == "UNIMOD:21" && p.target == "S").unwrap().into());
        let v = s.to_json(&[]);
        let var = &v["database"]["variable_mods"];
        assert_eq!(var["N"][0]["motif"], json!("N-{P}-[ST]"));
        assert_eq!(var["K"][0]["position"], json!("not_c_term"));
        assert_eq!(var["S"][0]["neutral_losses"], json!([97.976896]));
        // Sage reads it
        let builder: sage_core::database::Builder =
            serde_json::from_value(json!({"fasta": "x", "variable_mods": var.clone()})).unwrap();
        assert!(builder.make_parameters().is_ok());
        let back = Settings::from_json(&v).unwrap();
        let n = back.mods.iter().find(|m| m.target == "N").unwrap();
        assert_eq!(n.motif, "N-{P}-[ST]");
        assert_eq!(back.mods.iter().find(|m| m.target == "K").unwrap().position, SitePosition::NotCTerm);
        assert_eq!(parse_losses(&back.mods.iter().find(|m| m.target == "S").unwrap().losses).unwrap(), vec![97.976896]);
        // keys with rules, from a hand-written configuration
        let mut cfg = v.clone();
        cfg["database"]["variable_mods"] = json!({"internal_residue:K": [114.042927], "motif:[ST]-P": [79.966331]});
        let rows = Settings::from_json(&cfg).unwrap().mods;
        assert!(rows.iter().any(|m| m.target == "K" && m.position == SitePosition::Internal));
        assert_eq!(rows.iter().filter(|m| m.motif == "[ST]-P").count(), 2, "S and T");
        // checked
        let mut bad = Settings::default();
        bad.mods.push(Modification { target: "K".into(), mass: 1.0, motif: "N-x-[ST]".into(), ..Default::default() });
        bad.mods.push(Modification { target: "^".into(), mass: 1.0, position: SitePosition::Internal, ..Default::default() });
        bad.mods.push(Modification { target: "S".into(), mass: 1.0, losses: "abc".into(), ..Default::default() });
        let errors = bad.check().0;
        assert_eq!(errors.iter().filter(|e| e.starts_with("Modification `")).count(), 3, "{errors:?}");
    }

    /// Dimethyl presets: Sage's settings, read back, light label not in the table
    #[test]
    fn dimethyl_round_trips_and_is_checked() {
        let mut s = Settings::default();
        s.labels.enabled = true;
        s.labels.set(LabelPreset::DimethylTriplex);
        let v = s.to_json(&[]);
        let silac = &v["database"]["silac"];
        assert_eq!(silac["light"], json!("Kn28.0313"));
        assert_eq!(silac["heavy"], json!("Kn36.07567"));
        let core: sage_core::silac::SilacSettings = serde_json::from_value(silac.clone()).unwrap();
        assert!(core.validate().is_ok());
        assert_eq!(core, sage_core::silac::SilacSettings::dimethyl(true, true));
        assert_eq!(core.names(), ["light", "medium", "heavy"]);
        assert_eq!(Settings::from_json(&v).unwrap().labels.preset(), Some(LabelPreset::DimethylTriplex));
        // a search's own configuration lists the light label as fixed: not shown as a modification
        let mut echoed = v.clone();
        echoed["database"]["static_mods"]["K"] = json!({"mass": 28.0313, "name": "UNIMOD:36"});
        echoed["database"]["static_mods"]["^"] = json!({"mass": 28.0313, "name": "UNIMOD:36"});
        let back = Settings::from_json(&echoed).unwrap();
        assert!(back.mods.iter().all(|m| m.target != "K" && m.target != "^"), "{:?}", back.mods);
        assert_eq!(back.mods.len(), s.mods.len());
        let (errors, warnings) = s.check();
        assert!(errors.iter().all(|e| !e.contains("Labeling")), "{errors:?}");
        assert!(warnings.iter().any(|w| w.contains("Labeling") && w.contains("3 label states")));
        // another fixed modification on K clashes
        s.mods.push(Modification { target: "K".into(), mass: 229.1629, name: String::new(), kind: ModKind::Fixed, max_count: 0, ..Default::default() });
        assert!(s.check().0.iter().any(|e| e.contains("light label") && e.contains('K')));
        s.mods.pop();
        // a dimethylated lysine does not crosslink
        s.crosslink.enabled = true;
        assert!(s.check().1.iter().any(|w| w.contains("crosslinks through lysine")));
        // duplex: light and medium
        s.labels.set(LabelPreset::DimethylDuplex);
        let v = s.to_json(&[]);
        assert!(v["database"]["silac"].get("heavy").is_none());
        assert_eq!(Settings::from_json(&v).unwrap().labels.preset(), Some(LabelPreset::DimethylDuplex));
        // XNova's earlier dimethyl form reads too (its f32 masses print as
        // their shortest form: 32.056407 as 32.056408, the same f32)
        let old = json!({"database": {"silac": serde_json::to_value(sage_core::silac::SilacSettings::dimethyl(true, false)).unwrap()}});
        let back = Settings::from_json(&old).unwrap();
        assert_eq!(back.labels.light, "Kn28.0313");
        assert_eq!(back.labels.preset(), Some(LabelPreset::DimethylDuplex));
        assert_eq!(back.labels.core().unwrap(), sage_core::silac::SilacSettings::dimethyl(true, false));
    }

    /// An isotope-labelled linker: written as its heavy form's extra mass,
    /// read back, and accepted by sage.exe's settings
    #[test]
    fn heavy_linker_round_trips() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        assert!(s.to_json(&[])["crosslink"].get("heavy_linker").is_none());
        s.crosslink.heavy_linker = true;
        let v = s.to_json(&[]);
        let shift = v["crosslink"]["heavy_linker"].as_f64().unwrap();
        assert!((shift - 4.025107).abs() < 1e-5, "{shift}");
        let back = Settings::from_json(&v).unwrap();
        assert!(back.crosslink.heavy_linker && (back.crosslink.heavy_shift - shift).abs() < 1e-9);
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(core.validate().is_ok() && core.heavy_linker.is_some());
    }

    #[test]
    fn multivalent_option_round_trips_and_warns() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        // off: not written, Sage's default
        assert!(s.to_json(&[])["crosslink"].get("multivalent").is_none());
        s.crosslink.multivalent = true;
        s.crosslink.valency = 3;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["multivalent"], json!(3));
        let back = Settings::from_json(&v).unwrap();
        assert!(back.crosslink.multivalent);
        assert_eq!(back.crosslink.valency, 3);
        // Sage reads the same setting
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert_eq!(core.multivalent, Some(3));
        assert!(core.validate().is_ok());

        // the search-space warning, for non-cleavable and MS-cleavable linkers alike
        for reagent in [Reagent::Dss, Reagent::Dsso] {
            s.crosslink.reagent = reagent;
            s.crosslink.reset_stubs();
            let (errors, warnings) = s.check();
            assert!(errors.iter().all(|e| !e.contains("ultivalent")), "{reagent:?}: {errors:?}");
            assert!(warnings.iter().any(|w| w.contains("search space is very large") && w.contains("small protein subset")));
            let core: sage_core::crosslink::CrosslinkSettings =
                serde_json::from_value(s.to_json(&[])["crosslink"].clone()).unwrap();
            assert!(core.validate().is_ok(), "{reagent:?}");
        }
    }

    #[test]
    fn precursors_round_trip_and_lists_are_checked() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        // the MS1 finder: Sage's default, not written
        assert_eq!(s.crosslink.precursors, PrecursorSource::Ms1);
        assert!(s.to_json(&[])["crosslink"].get("precursors").is_none());
        s.crosslink.precursors = PrecursorSource::Instrument;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["precursors"], json!("instrument"));
        assert!(v["crosslink"].get("precursor_lists").is_none());
        assert_eq!(Settings::from_json(&v).unwrap().crosslink.precursors, PrecursorSource::Instrument);
        // lists: one path per line, blank lines left out; each must exist
        let dir = std::env::temp_dir().display().to_string();
        s.crosslink.precursors = PrecursorSource::File;
        s.crosslink.precursor_lists = format!("{dir}\n\n  C:/no/such/folder  \n");
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["precursor_lists"], json!([dir.clone(), "C:/no/such/folder"]));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.crosslink.precursors, PrecursorSource::File);
        assert_eq!(back.crosslink.precursor_list_paths(), vec![dir, "C:/no/such/folder".to_string()]);
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(core.validate().is_ok());
        let (errors, _) = s.check();
        assert!(errors.iter().any(|e| e.contains("Precursor list not found: C:/no/such/folder")), "{errors:?}");
        s.crosslink.precursor_lists.clear();
        let (errors, _) = s.check();
        assert!(errors.iter().any(|e| e.contains("add the lists")), "{errors:?}");
    }

    /// The crosslinker's diagnostic ions: a preset's are implied by its
    /// reagent (not written), edited ones and a custom reagent's are written
    /// with their kind, bonus and description, and read back; the scoring
    /// switch is written only when not Sage's default
    #[test]
    fn diagnostic_ions_round_trip() {
        use sage_core::crosslink::{LinkerIon, LinkerIonKind};
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Bs3;
        s.crosslink.reset_diagnostic();
        assert_eq!(s.crosslink.diagnostic_ions.len(), 6);
        assert!(!s.crosslink.diagnostic_edited());
        let v = s.to_json(&[]);
        assert!(v["crosslink"].get("diagnostic_ions").is_none());
        assert!(v["crosslink"].get("diagnostic_scoring").is_none());
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.crosslink.diagnostic_ions, s.crosslink.diagnostic_ions);

        // edited: a bonus, an ion of one's own, scoring off (on by default)
        assert!(s.crosslink.diagnostic_scoring);
        s.crosslink.diagnostic_ions[3].bonus = 2.0;
        s.crosslink.diagnostic_ions.push(LinkerIon {
            name: "Tris".into(),
            mass: 343.2227,
            kind: LinkerIonKind::Ion,
            bonus: 0.0,
            description: "Tris-quenched monolink N2".into(),
        });
        s.crosslink.diagnostic_scoring = false;
        assert!(s.crosslink.diagnostic_edited());
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["diagnostic_ions"].as_array().unwrap().len(), 7);
        assert_eq!(v["crosslink"]["diagnostic_ions"][6]["description"], json!("Tris-quenched monolink N2"));
        assert_eq!(v["crosslink"]["diagnostic_scoring"], json!(false));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.crosslink.diagnostic_ions, s.crosslink.diagnostic_ions);
        assert!(!back.crosslink.diagnostic_scoring);
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(core.validate().is_ok());
        assert_eq!(core.linker_ions(), s.crosslink.diagnostic_ions);

        // another preset brings its own ions; a custom reagent has none until added
        s.crosslink.reagent = Reagent::Dsso;
        s.crosslink.reset_diagnostic();
        assert!(s.crosslink.diagnostic_ions.iter().any(|i| i.name == "K+thiol-NH3"));
        s.crosslink.reagent = Reagent::Custom;
        s.crosslink.reset_diagnostic();
        assert!(s.crosslink.diagnostic_ions.is_empty() && !s.crosslink.diagnostic_edited());
        assert!(s.to_json(&[])["crosslink"].get("diagnostic_ions").is_none());
    }

    /// The retention-time check is on by default and written only when off
    #[test]
    fn retention_time_check_round_trips() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        assert!(s.crosslink.retention_time);
        let v = s.to_json(&[]);
        assert!(v["crosslink"].get("retention_time").is_none());
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(core.retention_time, "sage's default");

        s.crosslink.retention_time = false;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["retention_time"], json!(false));
        assert!(!Settings::from_json(&v).unwrap().crosslink.retention_time);
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(!core.retention_time);
    }

    #[test]
    fn favor_lysine_round_trips_and_applies_where_k_competes() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.residues = "KSTY".into();
        // on: Sage's default, not written
        assert!(s.crosslink.favor_lysine);
        assert!(s.to_json(&[])["crosslink"].get("favor_lysine").is_none());
        assert!(s.crosslink.favor_lysine_applies());
        s.crosslink.favor_lysine = false;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["favor_lysine"], json!(false));
        assert!(!Settings::from_json(&v).unwrap().crosslink.favor_lysine);
        let core: sage_core::crosslink::CrosslinkSettings = serde_json::from_value(v["crosslink"].clone()).unwrap();
        assert!(!core.favor_lysine);
        // whether it can change anything doesn't depend on it being on
        assert!(s.crosslink.favor_lysine_applies());
        // K only and EDC have no K vs S/T/Y choice; SDA's NHS ester end has
        s.crosslink.residues = "K".into();
        assert!(!s.crosslink.favor_lysine_applies());
        for (reagent, applies) in [(Reagent::Edc, false), (Reagent::Sda, true)] {
            let mut x = Settings::default();
            x.crosslink.enabled = true;
            x.crosslink.reagent = reagent;
            (x.crosslink.site1, x.crosslink.site2) = reagent.sites().unwrap();
            x.crosslink.two_sites = true;
            assert_eq!(x.crosslink.favor_lysine_applies(), applies, "{reagent:?}");
        }
    }

    #[test]
    fn classic_enzyme_blocks_map_to_presets() {
        let enzymes = |e: Value| {
            let s = Settings::from_json(&json!({"database": {"enzyme": e}})).unwrap();
            (s.enzymes, s.custom_enzymes, s.nonspecific)
        };
        assert_eq!(enzymes(json!({"cleave_at": "KR", "restrict": "P"})).0, vec!["trypsin"]);
        assert_eq!(enzymes(json!({"cleave_at": "D", "c_terminal": false})).0, vec!["asp-n"]);
        // Sage's defaults inside an enzyme block: KR without restriction
        assert_eq!(enzymes(json!({"missed_cleavages": 2})).0, vec!["trypsin/p"]);
        assert!(enzymes(json!({"cleave_at": ""})).2);
        let (names, custom, _) = enzymes(json!({"cleave_at": "$"}));
        assert!(names.is_empty() && custom[0].cleave_at == "$");
        assert_eq!(enzymes(json!({"enzymes": ["Lys-C", "GluC"]})).0, vec!["lys-c", "glu-c"]);

        // a single custom rule is written back in the classic form (so `$` works)
        let s = Settings::from_json(&json!({"database": {"enzyme": {"cleave_at": "$"}}})).unwrap();
        assert_eq!(s.to_json(&[])["database"]["enzyme"]["cleave_at"], json!("$"));
        assert!(s.check().0.iter().all(|e| !e.contains("Custom enzyme")));
    }

    #[test]
    fn preset_stub_masses_are_editable() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Dsso;
        s.crosslink.reset_stubs();
        // unedited preset stubs are implied by the reagent
        let v = s.to_json(&[]);
        assert!(v["crosslink"].get("cleavable").is_none());
        let back = Settings::from_json(&v).unwrap();
        assert_eq!((back.crosslink.stub_short, back.crosslink.stub_long), (54.01056, 103.9932));
        assert_eq!(back.crosslink.stub_alt, "85.98264");
        assert!(!back.crosslink.stubs_edited());

        // dropping the sulfenic acid stub writes an override next to the reagent
        s.crosslink.stub_alt.clear();
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["reagent"], json!("dsso"));
        assert_eq!(v["crosslink"]["cleavable"], json!({"short": 54.01056, "long": 103.9932, "alt": []}));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.crosslink.reagent, Reagent::Dsso);
        assert!(back.crosslink.stub_alt.is_empty());
        assert_eq!(back.to_json(&[]), v);

        // stubs must still add up to the linker mass
        s.crosslink.stub_long = 100.0;
        assert!(s.check().0.iter().any(|e| e.contains("must equal the linker mass")));
    }

    #[test]
    fn asymmetric_linkers_have_two_arms() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Clixlink;
        s.crosslink.reset_stubs();
        assert!(s.crosslink.has_second_arm());
        assert!(s.check().0.iter().all(|e| !e.contains("Cleavable")), "{:?}", s.check().0);
        // the preset is implied by the reagent
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["reagent"], json!("clixlink"));
        assert!(v["crosslink"].get("cleavable").is_none());

        // an edited second arm writes both arms
        s.crosslink.stub2_alt.clear();
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["cleavable"]["other"], json!({"short": 163.06333, "long": 213.04596, "alt": []}));
        let back = Settings::from_json(&v).unwrap();
        assert_eq!(back.crosslink.reagent, Reagent::Clixlink);
        assert_eq!(back.crosslink.stub_alt, "85.98264");
        assert!(back.crosslink.stub2_alt.is_empty());
        assert_eq!(back.to_json(&[]), v);

        // each arm's short stub + the other arm's long stub must make the linker
        s.crosslink.stub2_long = 200.0;
        assert!(s.check().0.iter().any(|e| e.contains("arm 1 short + arm 2 long")));

        // custom asymmetric linkers
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.reagent = Reagent::Custom;
        s.crosslink.custom_mass = 267.05653;
        s.crosslink.custom_cleavable = true;
        s.crosslink.asymmetric = true;
        s.crosslink.stub_short = 54.01056;
        s.crosslink.stub_long = 103.9932;
        let v = s.to_json(&[]);
        assert!(v["crosslink"]["cleavable"].get("other").is_some());
        let back = Settings::from_json(&v).unwrap();
        assert!(back.crosslink.custom_cleavable && back.crosslink.asymmetric);
        assert_eq!(back.to_json(&[]), v);
    }

    #[test]
    fn missing_keys_take_sage_defaults() {
        let s = Settings::from_json(&json!({"database": {"fasta": "x.fasta"}})).unwrap();
        assert_eq!(s.missed_cleavages, 0);
        assert!(s.mods.is_empty());
        assert!(!s.crosslink.enabled);
        assert_eq!(s.precursor_charge, (2, 4));
    }

    /// Run the release `sage.exe` on configurations written by the GUI, with
    /// native (e.g. `C:\...`) paths. Skipped when sage has not been built.
    #[test]
    fn generated_configs_run_in_sage() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..").canonicalize().unwrap();
        let sage = root.join("target").join("release").join(if cfg!(windows) { "sage.exe" } else { "sage" });
        if !sage.is_file() {
            eprintln!("skipped: {} not built", sage.display());
            return;
        }
        let data = root.join("tests");
        let mut cases = vec![("linear", Settings::default())];
        let mut dsso = Settings::default();
        dsso.crosslink.enabled = true;
        dsso.crosslink.reagent = Reagent::Dsso;
        cases.push(("dsso", dsso.clone()));
        // edited preset stubs, wider charge range
        dsso.crosslink.stub_alt.clear();
        dsso.precursor_charge = (3, 6);
        cases.push(("dsso_edited_stubs", dsso));
        let mut reflect = Settings::default();
        reflect.crosslink.enabled = true;
        reflect.crosslink.backend = Backend::Reflect;
        cases.push(("reflect", reflect));
        let mut edc = Settings::default();
        edc.enzymes = vec!["trypsin".into(), "asp-n".into(), "glu-c".into()];
        edc.crosslink.enabled = true;
        edc.crosslink.reagent = Reagent::Edc;
        (edc.crosslink.site1, edc.crosslink.site2) = Reagent::Edc.sites().unwrap();
        edc.crosslink.two_sites = true;
        cases.push(("edc_codigest", edc));
        let mut multi = Settings::default();
        multi.enzymes = vec!["trypsin".into(), "lys-c".into(), "chymotrypsin".into(), "proalanase".into()];
        cases.push(("multi_enzyme", multi));
        let mut quant = Settings::default();
        quant.crosslink.enabled = true;
        quant.lfq = true;
        quant.tmt = Tmt::Tmt6;
        quant.tmt_level = sage_core::tmt::QuantLevel::Ms2;
        cases.push(("xl_quant", quant));
        let mut clixlink = Settings::default();
        clixlink.crosslink.enabled = true;
        clixlink.crosslink.reagent = Reagent::Clixlink;
        clixlink.crosslink.reset_stubs();
        clixlink.crosslink.stub2_alt.clear();
        cases.push(("clixlink_edited_stubs", clixlink));
        let mut with_linear = Settings::default();
        with_linear.crosslink.enabled = true;
        with_linear.crosslink.linear_search = true;
        cases.push(("xl_with_linear", with_linear));

        for (name, mut s) in cases {
            let out = std::env::temp_dir().join(format!("sage-gui-test-{name}"));
            let _ = std::fs::remove_dir_all(&out);
            s.fasta = data.join("Q99536.fasta").display().to_string();
            s.spectra = vec![data.join("LQSRPAAPPAPGPGQLTLR.mzML").display().to_string()];
            s.output_directory = out.display().to_string();
            let (errors, _) = s.check();
            assert!(errors.is_empty(), "{name}: {errors:?}");

            std::fs::create_dir_all(&out).unwrap();
            let config = out.join("sage_search.json");
            std::fs::write(&config, serde_json::to_string_pretty(&s.to_json(&s.spectra)).unwrap()).unwrap();
            let run = std::process::Command::new(&sage)
                .arg(&config)
                .args(["--threads", "2"])
                .arg("--disable-telemetry-i-dont-want-to-improve-sage")
                .output()
                .unwrap();
            assert!(run.status.success(), "{name}: {}", String::from_utf8_lossy(&run.stderr));
            let results = if s.crosslink.enabled { "crosslinks.sage.tsv" } else { "results.sage.tsv" };
            let tsv = std::fs::read_to_string(out.join(results)).unwrap();
            if name == "linear" || name == "xl_with_linear" {
                let linear = std::fs::read_to_string(out.join("results.sage.tsv")).unwrap();
                assert!(linear.contains("LQSRPAAPPAPGPGQLTLR"), "{name}: linear search should identify the peptide");
            }
            if name == "xl_quant" {
                // reporter columns on every crosslink match, and an LFQ table
                let header = tsv.lines().next().unwrap();
                assert!(header.ends_with("ion_injection_time\ttmt_1\ttmt_2\ttmt_3\ttmt_4\ttmt_5\ttmt_6"), "{header}");
                let lfq = std::fs::read_to_string(out.join("crosslinks.lfq.tsv")).unwrap();
                assert!(lfq.starts_with("peptide_a\tpeptide_b"));
            }
            let _ = std::fs::remove_dir_all(&out);
        }
    }

    /// Each preset is sage.exe's reagent: its key, linker mass, stubs and sites
    #[test]
    fn reagent_presets_match_sage() {
        for r in Reagent::ALL.into_iter().filter(|r| *r != Reagent::Custom) {
            let core: sage_core::crosslink::Reagent = serde_json::from_value(serde_json::json!(r.key())).unwrap();
            assert!((r.mass().unwrap() - core.mass() as f64).abs() < 1e-4, "{r:?}");
            match (r.stubs(), core.stubs()) {
                (Some((short, long, alt)), Some(s)) => {
                    assert!((short - s.short as f64).abs() < 1e-4 && (long - s.long as f64).abs() < 1e-4, "{r:?}");
                    assert_eq!(alt.len(), s.alt.len(), "{r:?}");
                }
                (None, None) => {}
                _ => panic!("{r:?}: cleavable in one and not the other"),
            }
            match (r.sites(), core.sites()) {
                (Some((a, b)), Some((x, y))) => assert_eq!((a.to_spec(), b.to_spec()), (x.to_string(), y.to_string()), "{r:?}"),
                (None, None) => {}
                _ => panic!("{r:?}: two sites in one and not the other"),
            }
        }
    }

    /// Every reagent that leaves a linker on the protein has its H2O, NH3 and
    /// Tris monolinks, and each monolink is one of those, with Unimod's mass
    /// where it carries a Unimod name
    #[test]
    fn monolinks_are_the_linker_plus_its_quencher() {
        const QUENCH: [f64; 3] = [18.010565, 17.026549, 121.073893];
        let is = |m: &Preset, linker: f64| QUENCH.iter().any(|q| (m.mass - linker - q).abs() < 1e-5);
        for r in Reagent::ALL {
            let Some(linker) = r.mass() else { continue };
            let found = QUENCH.iter().filter(|q| MONOLINKS.iter().any(|m| (m.mass - linker - **q).abs() < 1e-5)).count();
            let none = matches!(r, Reagent::Edc | Reagent::Dmtmm | Reagent::Sda | Reagent::Tg2 | Reagent::Disulfide);
            assert_eq!(found, if none { 0 } else { 3 }, "{r:?}");
            // its row in the menu holds them
            let row: Vec<&Preset> = MONOLINKS.iter().filter(|m| Some(monolink_group_of(m)) == r.monolink_group()).collect();
            assert_eq!(row.len(), if none { 0 } else { 3 }, "{r:?}");
            assert!(row.iter().all(|m| is(m, linker)), "{r:?}");
            let mut quenchers: Vec<&str> = row.iter().map(|m| monolink_quencher(m)).collect();
            quenchers.sort_unstable();
            let all: &[&str] = if none { &[] } else { &["+H2O", "+NH3", "+Tris"] };
            assert_eq!(quenchers, all, "{r:?}");
        }
        for m in MONOLINKS {
            assert!(Reagent::ALL.iter().filter_map(|r| r.mass()).any(|l| is(m, l)), "{}", m.label);
            assert_eq!((m.target, m.kind), ("K", ModKind::Variable), "{}", m.label);
            if let Some(id) = crate::unimod::parse_accession(m.name) {
                let entry = &crate::unimod::bundled()[&id];
                assert!((entry.mono_mass - m.mass).abs() < 2e-6, "{}: Unimod has {}", m.label, entry.mono_mass);
            }
        }
    }

    /// "Proteins for crosslinks": written only when on, and only with the linear search
    #[test]
    fn linear_proteins_only_with_the_linear_search() {
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        assert!(s.to_json(&[])["crosslink"].get("linear_proteins").is_none());
        s.crosslink.linear_proteins = true;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["linear_proteins"], json!(true));
        let back = Settings::from_json(&v).unwrap();
        assert!(back.crosslink.linear_proteins && back.crosslink.linear_search);
        assert_eq!(back.to_json(&[]), v);
        // no linear search, no narrowing (sage.exe would refuse it)
        s.crosslink.linear_search = false;
        assert!(s.to_json(&[])["crosslink"].get("linear_proteins").is_none());

        // the spectra the linear search explains, left out: on its own too
        s.crosslink.linear_search = true;
        s.crosslink.linear_proteins = false;
        s.crosslink.skip_linear_spectra = true;
        let v = s.to_json(&[]);
        assert_eq!(v["crosslink"]["skip_linear_spectra"], json!(true));
        assert!(v["crosslink"].get("linear_proteins").is_none());
        let back = Settings::from_json(&v).unwrap();
        assert!(back.crosslink.skip_linear_spectra && !back.crosslink.linear_proteins);
        s.crosslink.linear_search = false;
        assert!(s.to_json(&[])["crosslink"].get("skip_linear_spectra").is_none());
    }
}
