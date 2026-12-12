//! Labeling: SILAC (stable isotope labelling by amino acids in cell culture),
//! dimethyl labelling and other MS1 labels.
//!
//! Each configured channel gives sites (residues, the peptide N-terminus or
//! C-terminus) a label, written in IonQuant's notation ([`parse_labels`]:
//! `K8.014199;R10.008269`, `Kn28.0313`) or as a map of sites to masses. Every
//! peptide is searched light and in each channel, with *all* of its labelled
//! sites carrying that channel's label: a peptide comes from one population of
//! cells, so mixed label states are not generated. Labels are registered
//! modifications (UNIMOD accessions for the usual labels), so precursor and
//! fragment masses, every output and every viewer carry them; a label on a
//! residue that already has a modification (acetyl-K, a static TMT) is one
//! combined modification. [`Labels`] knows which modifications are labels,
//! the channel of a peptide and its light form.
//!
//! [`quantify`] traces each identified species (a peptide, a peptide ion at
//! one charge, or a crosslinked species) in MS1 in every channel at once, with
//! the isotope grids, smoothing and time warping of LFQ, and integrates all
//! channels over one shared peak, so their ratios compare like with like. A
//! run's most intense channel keeps its area; each other channel takes it times
//! the median ratio of their matching isotope peaks across the peak's scans,
//! and is left out of a run where its trace does not follow the most intense
//! channel's (`min_channel_correlation`). FAIMS runs are traced at the
//! compensation voltages each species was identified at.
//! Species identified in one channel are quantified in the others too
//! (IonQuant's re-quantify); [`keep_identified`] undoes that for the channels
//! without an identification of their own. With details, each channel's
//! traced scans, isotopes, apex, isotope-envelope divergence and the
//! correlation of the channels' traces are measured too (FragPipe's label
//! tables).
//!
//! Chemical labels (dimethyl labelling) also label the peptide N-terminus
//! (`"^"`, IonQuant's `n`), and the light channel carries a label of its own
//! ([`SilacSettings::light`]), added as a static modification; each channel's
//! label is then registered as its difference to light, combined with the
//! light label into one modification (`Dimethyl:2H(4)`, UNIMOD:199). A
//! blocked N-terminus (e.g. protein N-terminal acetylation) stays unlabelled.
//! The peptide C-terminus (`"$"`, IonQuant's `c`, e.g. 18O labelling) works
//! the same way.

use crate::lfq::{Grid, LfqSettings, Peak, Traces, GRID_SIZE, N_ISOTOPES, RT_TOL};
use crate::mass::{Tolerance, NEUTRON, VALID_AA};
use crate::ml::retention_alignment::Alignment;
use crate::modification::{ModId, ModName, ModificationError, ModificationSpecificity, Modifications};
use crate::ms1quant::trace::voltage_key;
use crate::peptide::Peptide;
use crate::spectrum::ProcessedSpectrum;
use dashmap::DashMap;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Mutex;

/// One labelled channel (light is implicit)
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SilacChannel {
    /// `heavy`, `medium`
    pub name: String,
    /// Site → label mass: a residue (one letter), `^` (the peptide
    /// N-terminus) or `$` (the peptide C-terminus): `{"K": 8.014199, "R":
    /// 10.008269}`, or for dimethyl labelling `{"K": 32.056407, "^": 32.056407}`
    pub labels: BTreeMap<String, f32>,
}

/// `database.silac`: the labelled channels.
///
/// Read from either form:
/// * IonQuant's (FragPipe's Light / Medium / Heavy):
///   `{"light": "K0;R0", "medium": "K4.025107;R6.020129", "heavy": "K8.014199;R10.008269"}`
///   ([`parse_labels`]; a channel left empty is not searched, a site at mass 0
///   carries no label)
/// * XNova's: `{"light": {...}, "channels": [{"name": "heavy", "labels": {"K": 8.014199}}]}`
///
/// and written in XNova's.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
#[serde(try_from = "SilacInput")]
pub struct SilacSettings {
    /// Labels of the light channel itself, for chemical labelling (dimethyl
    /// light, `{"K": 28.0313, "^": 28.0313}`): added as static modifications.
    /// The channels' labels are their own full masses on those sites (each
    /// must label every light site). Empty for SILAC (light is unlabelled).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub light: BTreeMap<String, f32>,
    pub channels: Vec<SilacChannel>,
    /// Crosslinks between peptides of different channels (populations mixed
    /// before crosslinking). Off: a crosslink's peptides share a channel.
    #[serde(default)]
    pub mixed_crosslinks: bool,
}

/// One channel's labels as written: IonQuant's notation or a map
#[derive(Deserialize)]
#[serde(untagged)]
enum LabelInput {
    Text(String),
    Sites(BTreeMap<String, f32>),
}

impl LabelInput {
    /// Site → mass, sites named as [`SilacChannel::labels`] names them, the
    /// sites at mass 0 left out
    fn sites(self) -> Result<BTreeMap<String, f32>, String> {
        let mut sites = match self {
            LabelInput::Text(text) => parse_labels(&text)?,
            LabelInput::Sites(map) => {
                let text: Vec<String> = map
                    .iter()
                    .map(|(site, mass)| {
                        let site = match site.as_str() {
                            NTERM => "n",
                            CTERM => "c",
                            other => other,
                        };
                        format!("{site}{mass}")
                    })
                    .collect();
                parse_labels(&text.join(";"))?
            }
        };
        sites.retain(|_, mass| *mass != 0.0);
        Ok(sites)
    }
}

#[derive(Deserialize)]
struct ChannelInput {
    name: String,
    labels: LabelInput,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SilacInput {
    #[serde(default)]
    light: Option<LabelInput>,
    #[serde(default)]
    medium: Option<LabelInput>,
    #[serde(default)]
    heavy: Option<LabelInput>,
    #[serde(default)]
    channels: Vec<ChannelInput>,
    #[serde(default)]
    mixed_crosslinks: bool,
}

impl TryFrom<SilacInput> for SilacSettings {
    type Error = String;

    fn try_from(input: SilacInput) -> Result<Self, String> {
        let light = match input.light {
            Some(l) => l.sites().map_err(|e| format!("silac light: {e}"))?,
            None => BTreeMap::new(),
        };
        let listed = !input.channels.is_empty();
        let mut channels = Vec::new();
        for c in input.channels {
            let labels = c.labels.sites().map_err(|e| format!("silac channel {}: {e}", c.name))?;
            channels.push(SilacChannel { name: c.name, labels });
        }
        for (name, labels) in [("medium", input.medium), ("heavy", input.heavy)] {
            let Some(labels) = labels else { continue };
            let labels = labels.sites().map_err(|e| format!("silac {name}: {e}"))?;
            if labels.is_empty() {
                continue;
            }
            if listed {
                return Err("silac: give the labelled channels as \"channels\" or as \"medium\" / \"heavy\", not both".into());
            }
            channels.push(SilacChannel { name: name.into(), labels });
        }
        Ok(SilacSettings { light, channels, mixed_crosslinks: input.mixed_crosslinks })
    }
}

/// At most this many labelled channels (plus light)
pub const MAX_CHANNELS: usize = 4;

/// The peptide N-terminus and C-terminus as label sites
pub const NTERM: &str = "^";
pub const CTERM: &str = "$";

/// Read labels in IonQuant's notation (FragPipe's Light, Medium and Heavy
/// fields): `<sites><mass>;<sites><mass>;...`, the sites being residues
/// (`A`-`Z`), `n` (the peptide N-terminus), `c` (the C-terminus) and `*` (any
/// residue): `K8.014199;R10.008269`, `Kn28.0313`. A residue named on its own
/// takes its own mass over `*`'s. Sites at mass 0 are kept (`K0;R0`: light
/// SILAC, no label).
///
/// Returns site → mass, sites named as [`SilacChannel::labels`] names them
/// (`K`, `^`, `$`)
pub fn parse_labels(text: &str) -> Result<BTreeMap<String, f32>, String> {
    let mut out: BTreeMap<String, f32> = BTreeMap::new();
    let mut any: Option<f32> = None;
    for item in text.split(';') {
        let item = item.trim();
        if item.is_empty() {
            continue;
        }
        let split = item.find(|c: char| !(c.is_ascii_alphabetic() || c == '*')).unwrap_or(item.len());
        let (sites, mass) = item.split_at(split);
        if sites.is_empty() {
            return Err(format!("{item:?}: name the labelled sites before the mass (A-Z, n, c or *), e.g. K8.014199"));
        }
        let mass: f32 = mass.trim().parse().map_err(|_| format!("{item:?}: {:?} is not a mass", mass.trim()))?;
        if !mass.is_finite() {
            return Err(format!("{item:?}: the mass must be finite"));
        }
        for c in sites.chars() {
            let site = match c {
                '*' => {
                    if any.is_some_and(|m| m != mass) {
                        return Err(format!("{item:?}: * given twice with different masses"));
                    }
                    any = Some(mass);
                    continue;
                }
                'n' => NTERM.to_string(),
                'c' => CTERM.to_string(),
                c if c.is_ascii_uppercase() && VALID_AA.contains(&(c as u8)) => c.to_string(),
                c => {
                    return Err(format!(
                        "{item:?}: {c:?} is not a residue (A-Z), n (the N-terminus), c (the C-terminus) or * (any residue)"
                    ))
                }
            };
            if let Some(&before) = out.get(&site) {
                if before != mass {
                    return Err(format!("{item:?}: {c} is given twice ({before} and {mass})"));
                }
            }
            out.insert(site, mass);
        }
    }
    if let Some(mass) = any {
        for &aa in VALID_AA.iter() {
            out.entry((aa as char).to_string()).or_insert(mass);
        }
    }
    Ok(out)
}

/// Labels in IonQuant's notation, as FragPipe writes them: each residue on
/// its own (`*` when every residue has the same mass), a terminus with the
/// first residue of its mass: `K8.014199;R10.008269`, `K0;R0`, `Kn28.0313`
pub fn format_labels(labels: &BTreeMap<String, f32>) -> String {
    let mut items: Vec<(String, f32)> = Vec::new();
    let residues: Vec<(&String, f32)> =
        labels.iter().filter(|(s, _)| s.as_str() != NTERM && s.as_str() != CTERM).map(|(s, &m)| (s, m)).collect();
    let every = residues.len() == VALID_AA.len()
        && residues.windows(2).all(|w| w[0].1.to_bits() == w[1].1.to_bits())
        && VALID_AA.iter().all(|&aa| residues.iter().any(|(r, _)| r.as_bytes() == [aa]));
    match (every, residues.first()) {
        (true, Some(&(_, mass))) => items.push(("*".to_string(), mass)),
        _ => items.extend(residues.iter().map(|(r, m)| (r.to_string(), *m))),
    }
    for (site, letter) in [(NTERM, 'n'), (CTERM, 'c')] {
        let Some(&mass) = labels.get(site) else { continue };
        match items.iter_mut().find(|(_, m)| m.to_bits() == mass.to_bits()) {
            Some(item) => item.0.push(letter),
            None => items.push((letter.to_string(), mass)),
        }
    }
    items.iter().map(|(sites, mass)| format!("{sites}{mass}")).collect::<Vec<_>>().join(";")
}

impl SilacSettings {
    /// IonQuant's Light, Medium and Heavy labels ([`parse_labels`]; a channel
    /// left empty, or with every site at mass 0, is not searched)
    pub fn from_labels(light: &str, medium: &str, heavy: &str, mixed_crosslinks: bool) -> Result<SilacSettings, String> {
        let text = |s: &str| (!s.trim().is_empty()).then(|| LabelInput::Text(s.to_string()));
        SilacSettings::try_from(SilacInput {
            light: text(light),
            medium: text(medium),
            heavy: text(heavy),
            channels: Vec::new(),
            mixed_crosslinks,
        })
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.channels.is_empty() {
            return Err("silac: give at least one labelled channel".into());
        }
        if self.channels.len() > MAX_CHANNELS {
            return Err(format!("silac: at most {MAX_CHANNELS} labelled channels"));
        }
        let site_ok = |site: &str| {
            site == NTERM || site == CTERM || (site.len() == 1 && site.bytes().all(|b| crate::mass::VALID_AA.contains(&b)))
        };
        for (site, &mass) in &self.light {
            if !site_ok(site) {
                return Err(format!(
                    "silac: light label site {site:?} is not a residue (one letter), \"^\" (N-terminus) or \"$\" (C-terminus)"
                ));
            }
            if !mass.is_finite() || mass <= 0.0 {
                return Err(format!("silac: light label mass of {site} must be positive"));
            }
        }
        let mut names = vec!["light".to_string()];
        let mut seen: Vec<&BTreeMap<String, f32>> = Vec::new();
        for c in &self.channels {
            let name = c.name.trim().to_ascii_lowercase();
            if name.is_empty() || names.contains(&name) {
                return Err(format!("silac: channel names must be distinct and not \"light\" ({:?})", c.name));
            }
            names.push(name);
            if c.labels.is_empty() {
                return Err(format!("silac: channel {} labels no residue", c.name));
            }
            for (residue, &mass) in &c.labels {
                if !site_ok(residue) {
                    return Err(format!(
                        "silac: {residue:?} is not a residue (one letter, e.g. \"K\"), the N-terminus (\"^\") or the C-terminus (\"$\")"
                    ));
                }
                if !mass.is_finite() || mass <= 0.0 {
                    return Err(format!("silac: label mass of {residue} in {} must be positive", c.name));
                }
                if self.light.get(residue).is_some_and(|light| (light - mass).abs() < 1e-4) {
                    return Err(format!("silac: channel {} labels {residue} with the light label's mass", c.name));
                }
            }
            if let Some(site) = self.light.keys().find(|site| !c.labels.contains_key(*site)) {
                return Err(format!(
                    "silac: channel {} must label every site the light channel labels ({site})",
                    c.name
                ));
            }
            if seen.contains(&&c.labels) {
                return Err(format!("silac: channel {} has the same labels as another", c.name));
            }
            seen.push(&c.labels);
        }
        Ok(())
    }

    /// Channel names, light first
    pub fn names(&self) -> Vec<String> {
        std::iter::once("light".to_string()).chain(self.channels.iter().map(|c| c.name.clone())).collect()
    }

    /// The labels of a channel by name (`light` too), in IonQuant's notation
    pub fn labels_of(&self, name: &str) -> Option<String> {
        if name == "light" {
            return Some(format_labels(&self.light));
        }
        self.channels.iter().find(|c| c.name == name).map(|c| format_labels(&c.labels))
    }

    /// The light labels as static modifications (named with their UNIMOD
    /// accession when known)
    pub fn light_static_mods(&self) -> Vec<(ModificationSpecificity, crate::modification::ModEntry)> {
        self.light
            .iter()
            .filter_map(|(site, &mass)| {
                let specificity: ModificationSpecificity = site.parse().ok()?;
                let name: Option<ModName> = accession(mass).and_then(|a| a.parse().ok());
                let entry = match name {
                    Some(name) => crate::modification::ModEntry::Detailed(crate::modification::DetailedMod {
                        mass,
                        max_count: None,
                        name: Some(name),
                        ..Default::default()
                    }),
                    None => crate::modification::ModEntry::Mass(mass),
                };
                Some((specificity, entry))
            })
            .collect()
    }

    /// Dimethyl labelling (Boersema et al. 2009): light (CH2O), and medium
    /// (CD2O) and/or heavy (13CD2O with NaBD3CN) on K and the N-terminus
    pub fn dimethyl(medium: bool, heavy: bool) -> SilacSettings {
        let sites = |mass: f32| [("K".to_string(), mass), (NTERM.to_string(), mass)].into();
        let mut channels = Vec::new();
        if medium {
            channels.push(SilacChannel { name: "medium".into(), labels: sites(DIMETHYL_MEDIUM) });
        }
        if heavy {
            channels.push(SilacChannel { name: "heavy".into(), labels: sites(DIMETHYL_HEAVY) });
        }
        SilacSettings { light: sites(DIMETHYL_LIGHT), channels, mixed_crosslinks: false }
    }
}

/// Dimethyl (UNIMOD:36), Dimethyl:2H(4) (UNIMOD:199), Dimethyl:2H(6)13C(2) (UNIMOD:330)
pub const DIMETHYL_LIGHT: f32 = 28.0313;
pub const DIMETHYL_MEDIUM: f32 = 32.056407;
pub const DIMETHYL_HEAVY: f32 = 36.07567;

/// UNIMOD accessions of the usual labels, which ProForma readers (Annotator)
/// know
fn accession(mass: f32) -> Option<&'static str> {
    const KNOWN: [(f32, &str); 9] = [
        // dimethyl labelling: light, medium (CD2O), heavy (13CD2O, NaBD3CN)
        (DIMETHYL_LIGHT, "UNIMOD:36"),
        (DIMETHYL_MEDIUM, "UNIMOD:199"),
        (DIMETHYL_HEAVY, "UNIMOD:330"),
        // Label:13C(6)15N(2): Lys8
        (8.014199, "UNIMOD:259"),
        // Label:13C(6)15N(4): Arg10
        (10.008269, "UNIMOD:267"),
        // Label:13C(6): Lys6, Arg6
        (6.020129, "UNIMOD:188"),
        // Label:2H(4): Lys4
        (4.025107, "UNIMOD:481"),
        // Label:18O(2) and Label:18O(1): C-terminal 18O labelling
        (4.008491, "UNIMOD:193"),
        (2.004246, "UNIMOD:258"),
    ];
    KNOWN.iter().find(|(m, _)| (m - mass).abs() < 1e-3).map(|(_, n)| *n)
}

/// Can a modification of `specificity` sit on residue `residue`?
fn on_residue(specificity: ModificationSpecificity, residue: u8) -> bool {
    use ModificationSpecificity::*;
    match specificity {
        Residue(r) => r == residue,
        PeptideN(Some(r)) | PeptideC(Some(r)) | ProteinN(Some(r)) | ProteinC(Some(r)) => r == residue,
        _ => false,
    }
}

/// The labels of one terminus (the peptide N- or C-terminus)
#[derive(Clone, Debug, Default)]
struct Terminus {
    /// Per labelled channel (channel `c` at `c - 1`): its label (the
    /// difference to light) and the mass it adds
    label: Vec<Option<(ModId, f32)>>,
    /// (channel, terminal modification already there) → both together
    combined: HashMap<(u8, ModId), ModId>,
    /// Terminal modification → (channel, the modification without the label)
    reverse: HashMap<ModId, (u8, Option<ModId>)>,
}

impl Terminus {
    /// The modification of channel `c` on a light terminus carrying
    /// `existing`, and the mass it adds; `None` if the channel does not label
    /// it or the terminus is blocked
    fn get(&self, c: u8, existing: Option<ModId>) -> Option<(ModId, f32)> {
        let (id, mass) = self.label.get(c as usize - 1).copied().flatten()?;
        match existing {
            None => Some((id, mass)),
            Some(base) => self.combined.get(&(c, base)).map(|&both| (both, mass)),
        }
    }

    /// Register channel `c`'s label `id` (adding `mass`), and its
    /// combinations with the configured modifications of this terminus. With
    /// a light terminal label, only that is relabelled: another terminal
    /// modification blocks the terminus
    #[allow(clippy::too_many_arguments)]
    fn register(
        &mut self,
        c: u8,
        id: ModId,
        mass: f32,
        light: Option<f32>,
        n_terminal: bool,
        configured: &[(ModificationSpecificity, ModId)],
        registry: &mut Modifications,
    ) -> Result<(), ModificationError> {
        use ModificationSpecificity::*;
        self.reverse.insert(id, (c, None));
        for &(specificity, base) in configured {
            let here = match n_terminal {
                true => matches!(specificity, PeptideN(_) | ProteinN(_)),
                false => matches!(specificity, PeptideC(_) | ProteinC(_)),
            };
            let plain = if n_terminal { PeptideN(None) } else { PeptideC(None) };
            let relabels = match light {
                Some(light) => specificity == plain && (registry.get(base).mass - light).abs() < 1e-4,
                None => true,
            };
            if !here || !relabels {
                continue;
            }
            let total = registry.get(base).mass + mass;
            let both = registry.insert(total, named(total).as_ref())?;
            self.combined.insert((c, base), both);
            self.reverse.insert(both, (c, Some(base)));
        }
        Ok(())
    }
}

/// A label's name: its UNIMOD accession when known
fn named(mass: f32) -> Option<ModName> {
    accession(mass).and_then(|a| a.parse().ok())
}

/// The labels of a database, as modification ids
#[derive(Clone, Debug, Default)]
pub struct Labels {
    /// `light`, then each channel's name
    pub names: Vec<String>,
    /// Per labelled channel (channel `c` at `c - 1`): residue → (label, mass)
    channels: Vec<HashMap<u8, (ModId, f32)>>,
    /// (channel, residue, modification already there) → both together
    combined: HashMap<(u8, u8, ModId), ModId>,
    /// (modification, residue) → (channel, the modification without the label)
    reverse: HashMap<(ModId, u8), (u8, Option<ModId>)>,
    /// Residues labelled in some channel
    residues: Vec<u8>,
    /// The peptide N-terminus' and C-terminus' labels
    nterm: Terminus,
    cterm: Terminus,
    pub mixed_crosslinks: bool,
}

impl Labels {
    /// Register the labels of `settings` in `registry`, and each configured
    /// modification (`configured`) of a labelled site combined with its label
    pub fn register(
        settings: &SilacSettings,
        registry: &mut Modifications,
        configured: &[(ModificationSpecificity, ModId)],
    ) -> Result<Labels, ModificationError> {
        let mut labels = Labels {
            names: settings.names(),
            mixed_crosslinks: settings.mixed_crosslinks,
            ..Default::default()
        };
        for (k, channel) in settings.channels.iter().enumerate() {
            let c = k as u8 + 1;
            let mut map = HashMap::new();
            let (mut nterm, mut cterm) = (None, None);
            for (site, &full) in &channel.labels {
                // registered as the difference to light (all of it for SILAC)
                let light = settings.light.get(site).copied();
                let mass = full - light.unwrap_or(0.0);
                let id = registry.insert(mass, named(mass).as_ref())?;
                if site == NTERM || site == CTERM {
                    let n_terminal = site == NTERM;
                    let terminus = if n_terminal { &mut labels.nterm } else { &mut labels.cterm };
                    terminus.register(c, id, mass, light, n_terminal, configured, registry)?;
                    if n_terminal {
                        nterm = Some((id, mass));
                    } else {
                        cterm = Some((id, mass));
                    }
                    continue;
                }
                let r = site.as_bytes()[0];
                map.insert(r, (id, mass));
                labels.reverse.insert((id, r), (c, None));
                if !labels.residues.contains(&r) {
                    labels.residues.push(r);
                }
                for &(specificity, base) in configured {
                    if !on_residue(specificity, r) {
                        continue;
                    }
                    let total = registry.get(base).mass + mass;
                    let both = registry.insert(total, named(total).as_ref())?;
                    labels.combined.insert((c, r, base), both);
                    labels.reverse.insert((both, r), (c, Some(base)));
                }
            }
            labels.channels.push(map);
            labels.nterm.label.push(nterm);
            labels.cterm.label.push(cterm);
        }
        Ok(labels)
    }

    /// Light channel plus labelled ones
    pub fn len(&self) -> usize {
        self.channels.len() + 1
    }

    pub fn is_empty(&self) -> bool {
        false
    }

    /// The label modifications themselves (not combined with another)
    pub fn label_ids(&self) -> Vec<ModId> {
        let mut ids: Vec<ModId> = self
            .channels
            .iter()
            .flat_map(|m| m.values().map(|v| v.0))
            .chain(self.nterm.label.iter().flatten().map(|v| v.0))
            .chain(self.cterm.label.iter().flatten().map(|v| v.0))
            .collect();
        ids.sort();
        ids.dedup();
        ids
    }

    /// Combined modifications of a label with one of `bases`
    pub fn combined_with(&self, bases: &[ModId]) -> Vec<ModId> {
        self.combined.iter().filter(|((_, _, base), _)| bases.contains(base)).map(|(_, &id)| id).collect()
    }

    /// `peptide` (light) in channel `c`, every labelled site carrying the
    /// label; `None` if the channel labels none of its sites, or cannot label
    /// a modified residue of it. Channel 0 is the peptide itself.
    pub fn state(&self, peptide: &Peptide, c: u8) -> Option<Peptide> {
        if c == 0 {
            return Some(peptide.clone());
        }
        let labels = self.channels.get(c as usize - 1)?;
        let mut p = peptide.clone();
        let mut any = false;
        for i in 0..p.sequence.len() {
            let aa = p.sequence[i];
            let Some(&(id, mass)) = labels.get(&aa) else { continue };
            let labelled = match p.modifications[i] {
                None => Some(id),
                Some(m) => self.combined.get(&(c, aa, m)).copied(),
            };
            p.modifications[i] = Some(labelled?);
            p.monoisotopic += mass;
            any = true;
        }
        if let Some((id, mass)) = self.nterm.get(c, p.nterm) {
            p.nterm = Some(id);
            p.monoisotopic += mass;
            any = true;
        }
        if let Some((id, mass)) = self.cterm.get(c, p.cterm) {
            p.cterm = Some(id);
            p.monoisotopic += mass;
            any = true;
        }
        any.then_some(p)
    }

    /// `peptide` (light) and the peptide in each channel that labels any of
    /// its sites ([`Labels::state`])
    pub fn states(&self, peptide: Peptide) -> Vec<Peptide> {
        let mut out = Vec::with_capacity(self.len());
        for c in 1..self.len() as u8 {
            if let Some(p) = self.state(&peptide, c) {
                out.push(p);
            }
        }
        out.insert(0, peptide);
        out
    }

    /// The channel of a peptide: `0` light, `None` if it has no site that
    /// any channel labels (all channels look the same)
    pub fn channel(&self, peptide: &Peptide) -> Option<u8> {
        let mut labellable = false;
        for (terminus, existing) in [(&self.nterm, peptide.nterm), (&self.cterm, peptide.cterm)] {
            if terminus.reverse.is_empty() {
                continue;
            }
            if let Some(&(c, _)) = existing.and_then(|m| terminus.reverse.get(&m)) {
                return Some(c);
            }
            labellable |= (1..self.len() as u8).any(|c| terminus.get(c, existing).is_some());
        }
        for (i, aa) in peptide.sequence.iter().enumerate() {
            if !self.residues.contains(aa) {
                continue;
            }
            labellable = true;
            if let Some(m) = peptide.modifications[i] {
                if let Some(&(c, _)) = self.reverse.get(&(m, *aa)) {
                    return Some(c);
                }
            }
        }
        labellable.then_some(0)
    }

    /// FragPipe's `Label Count` of a (light) peptide: its sites that some
    /// channel labels (residues and termini)
    pub fn label_count(&self, peptide: &Peptide) -> usize {
        let residues = peptide.sequence.iter().filter(|aa| self.residues.contains(aa)).count();
        let terminal = |t: &Terminus, existing: Option<ModId>| (1..self.len() as u8).any(|c| t.get(c, existing).is_some());
        residues + terminal(&self.nterm, peptide.nterm) as usize + terminal(&self.cterm, peptide.cterm) as usize
    }

    /// The light form of a peptide (labels removed)
    pub fn unlabel(&self, peptide: &Peptide) -> Peptide {
        let mut p = peptide.clone();
        if let Some(&(c, base)) = p.nterm.and_then(|m| self.nterm.reverse.get(&m)) {
            p.nterm = base;
            p.monoisotopic -= self.nterm.label[c as usize - 1].map_or(0.0, |l| l.1);
        }
        if let Some(&(c, base)) = p.cterm.and_then(|m| self.cterm.reverse.get(&m)) {
            p.cterm = base;
            p.monoisotopic -= self.cterm.label[c as usize - 1].map_or(0.0, |l| l.1);
        }
        for i in 0..p.sequence.len() {
            let aa = p.sequence[i];
            let Some(m) = p.modifications[i] else { continue };
            if let Some(&(c, base)) = self.reverse.get(&(m, aa)) {
                p.modifications[i] = base;
                p.monoisotopic -= self.channels[c as usize - 1][&aa].1;
            }
        }
        p
    }

    /// Mass added to the light form of `peptide` by channel `channel`
    pub fn shift(&self, peptide: &Peptide, channel: u8) -> f32 {
        if channel == 0 {
            return 0.0;
        }
        let labels = &self.channels[channel as usize - 1];
        let residues: f32 = peptide.sequence.iter().filter_map(|aa| labels.get(aa).map(|l| l.1)).sum();
        residues
            + self.nterm.get(channel, peptide.nterm).map_or(0.0, |l| l.1)
            + self.cterm.get(channel, peptide.cterm).map_or(0.0, |l| l.1)
    }
}

/// One identification to quantify
#[derive(Clone, Debug)]
pub struct Identified {
    /// The species across channels: e.g. its light form
    pub key: String,
    pub channel: u8,
    pub file_id: usize,
    pub rt: f32,
    /// Precursor inverse ion mobility, 0 without
    pub ims: f32,
    pub score: f32,
    /// Neutral mass of the species in each channel, light first
    pub masses: Vec<f32>,
    /// Theoretical isotope envelope
    pub envelope: [f32; N_ISOTOPES],
    /// Trace this precursor charge only (a peptide ion); `None`: every
    /// charge of the search, summed
    pub charge: Option<u8>,
    /// The FAIMS compensation voltage of its MS2 scan (`None` without FAIMS).
    /// A FAIMS run's voltages each pass other ions, so a species is traced in
    /// the MS1 scans of its identifications' voltages only
    pub faims_cv: Option<f32>,
}

/// What one channel of a species shows in one run, over the shared peak
/// (FragPipe's label tables)
#[derive(Clone, Debug, PartialEq)]
pub struct ChannelPeak {
    /// MS1 scans of the peak with the channel's monoisotopic peak
    pub scans: u32,
    /// Isotopes (of the first three) found in at least one scan of the peak
    pub isotopes: u8,
    /// The channel's apex, in the run's own retention time (minutes)
    pub apex_rt: f32,
    /// Kullback-Leibler divergence of the channel's isotope envelope, summed
    /// over the peak, from the theoretical one; NaN without signal
    pub kl: f64,
    /// Normalized spectral angle of that envelope against the theoretical one
    pub spectral_angle: f64,
}

impl Default for ChannelPeak {
    fn default() -> Self {
        ChannelPeak { scans: 0, isotopes: 0, apex_rt: f32::NAN, kl: f64::NAN, spectral_angle: 0.0 }
    }
}

impl ChannelPeak {
    /// Is this a peak of the channel's own: at least `min_scans` MS1 scans
    /// with its monoisotopic peak and `min_isotopes` isotopes (IonQuant's
    /// feature criteria), its isotope envelope at `spectral_angle` or better
    pub fn passes(&self, lfq: &LfqSettings) -> bool {
        self.scans as usize >= lfq.min_scans.max(1)
            && self.isotopes as usize >= lfq.min_isotopes.max(1)
            && self.spectral_angle >= lfq.spectral_angle
    }
}

/// One quantified species
#[derive(Clone, Debug)]
pub struct SilacQuant {
    /// Its identifications (indices into the input), best first
    pub identifications: Vec<usize>,
    /// The shared MS1 peak: score and spectral angle
    pub peak: Peak,
    /// Integrated intensity, `areas[run][channel]`
    pub areas: Vec<Vec<f64>>,
    /// With details: `channels[run][channel]`; empty without
    pub channels: Vec<Vec<ChannelPeak>>,
    /// With details: per run, the Pearson correlation of each pair of
    /// channels' traces over the peak, at [`pair_index`]; NaN where a trace
    /// is flat. Empty without details
    pub correlations: Vec<Vec<f32>>,
}

/// Where the channel pair `(a, b)`, `a < b`, of `n` channels sits among the
/// pairs `(0, 1), (0, 2), ..., (1, 2), ...` ([`SilacQuant::correlations`])
pub fn pair_index(a: usize, b: usize, n: usize) -> usize {
    debug_assert!(a < b && b < n);
    a * (n - 1) - a * a.saturating_sub(1) / 2 + (b - a - 1)
}

/// Runs need at least this many shared species for a retention-time fit
const MIN_ALIGNMENT_POINTS: usize = 3;

/// Weighted median of `(value, weight)` points
fn weighted_median(points: &mut Vec<(f64, f64)>) -> Option<f64> {
    points.retain(|p| p.0.is_finite() && p.1 > 0.0);
    if points.is_empty() {
        return None;
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: f64 = points.iter().map(|p| p.1).sum();
    let mut acc = 0.0;
    for p in points.iter() {
        acc += p.1;
        if acc >= total / 2.0 {
            return Some(p.0);
        }
    }
    points.last().map(|p| p.0)
}

/// Each (run, channel) row's intensity over the integrated window (rows come
/// in groups of `n_ch` per run). A run's most intense channel keeps its area
/// (the envelope-weighted sum of its isotopes, as label-free); each other
/// channel takes that area times its ratio to it, the median of the ratios of
/// their isotope peaks (those of at least a fifth of the envelope's largest)
/// in each time bin of the peak, weighted by sqrt(a b), as MaxQuant takes a
/// SILAC ratio from the ratios of matching isotope peaks. Interference adds to
/// some isotopes and some scans; it moves this median much less than the sum.
/// On PRIDE PXD022659 (SILAC dilutions, 70 to 10% heavy) it took the peptide
/// ratios' mean absolute deviation from 0.36-0.69 to 0.35-0.68 and put the
/// 30% and 10% heavy medians 0.04-0.09 closer to the design.
/// Channels whose monoisotopic peak sits on an isotope peak of a lighter
/// channel: 1 to 5 isotope spacings above it, within twice the MS1 tolerance
/// `ppm` (the d4 form of a labelled linker: 4.0251 Da, 0.012 Da off four
/// spacings, 3.3 ppm at 3.5 kDa; Lys4 likewise). Their monoisotopic peak is
/// left out of the ratios, as XiQ leaves it out (Fischer et al., J Proteomics
/// 2013)
fn overlapped(masses: &[f32], ppm: f32) -> Vec<bool> {
    masses
        .iter()
        .map(|&m| {
            masses.iter().any(|&lighter| {
                let d = m - lighter;
                let n = (d / NEUTRON).round();
                (1.0..=5.0).contains(&n) && (d - n * NEUTRON).abs() <= 2.0 * ppm * 1e-6 * m
            })
        })
        .collect()
}

fn robust_areas(grid: &Grid, traces: &Traces, n_ch: usize, overlap: &[bool]) -> Option<Vec<f64>> {
    let (left, right) = traces.window?;
    let rows = traces.dot_product.rows;
    let cols = traces.dot_product.cols as isize;
    let e = grid.distribution;
    let top = e.iter().copied().fold(0.0f32, f32::max);
    let isotopes: Vec<usize> = (0..N_ISOTOPES).filter(|&k| e[k] > 0.0 && e[k] >= top / 5.0).collect();
    let warps = traces.warps();
    let value = |row: usize, k: usize, i: usize| -> f64 {
        let j = i as isize + warps.get(row).copied().unwrap_or(0);
        match j >= 0 && j < cols {
            true => grid.matrix[(row * N_ISOTOPES + k, j as usize)],
            false => 0.0,
        }
    };
    let mut out: Vec<f64> = (0..rows).map(|row| traces.dot_product.row_slice(row)[left..=right].iter().sum()).collect();
    for run in 0..rows / n_ch.max(1) {
        let Some(best) = (0..n_ch).max_by(|&a, &b| out[run * n_ch + a].total_cmp(&out[run * n_ch + b])) else { continue };
        let reference = run * n_ch + best;
        if out[reference] <= 0.0 {
            continue;
        }
        for c in (0..n_ch).filter(|&c| c != best) {
            let row = run * n_ch + c;
            let mut points = Vec::new();
            for &k in &isotopes {
                // a monoisotopic peak on another channel's isotope peak
                if k == 0 && (overlap.get(c).copied().unwrap_or(false) || overlap.get(best).copied().unwrap_or(false)) {
                    continue;
                }
                for i in left..=right {
                    let (a, b) = (value(reference, k, i), value(row, k, i));
                    if a > 0.0 && b > 0.0 {
                        points.push(((b / a).ln(), (a * b).sqrt()));
                    }
                }
            }
            if let Some(r) = weighted_median(&mut points) {
                out[row] = out[reference] * r.exp();
            }
        }
    }
    Some(out)
}

fn aligned(a: &Alignment, rt: f32) -> f32 {
    a.transform(rt)
}

/// Retention-time alignment of each run onto the consensus run, fitted on
/// species identified in at least two runs (as crosslink LFQ), by `method`
fn align(
    ids: &[Identified],
    species: &[Vec<usize>],
    ms1: &[ProcessedSpectrum],
    n_files: usize,
    method: crate::ml::retention_alignment::AlignmentMethod,
    offset: &dyn Fn(u8) -> f32,
) -> Vec<Alignment> {
    let mut max_rt = vec![0.0f32; n_files];
    for s in ms1 {
        if let Some(x) = max_rt.get_mut(s.file_id) {
            *x = x.max(s.scan_start_time);
        }
    }
    for id in ids {
        if let Some(x) = max_rt.get_mut(id.file_id) {
            *x = x.max(id.rt);
        }
    }
    for x in &mut max_rt {
        if *x <= 0.0 {
            *x = 1.0;
        }
    }
    let mut points: Vec<Vec<(f64, f64)>> = vec![Vec::new(); n_files];
    for members in species {
        let mut per_file: HashMap<usize, f32> = HashMap::new();
        for &i in members {
            per_file.entry(ids[i].file_id).or_insert((ids[i].rt - offset(ids[i].channel)) / max_rt[ids[i].file_id]);
        }
        if per_file.len() < 2 {
            continue;
        }
        let consensus = crate::ml::retention_alignment::consensus(
            &mut per_file.values().map(|&v| v as f64).collect::<Vec<_>>(),
            method,
        );
        for (&file, &rt) in &per_file {
            points[file].push((rt as f64, consensus));
        }
    }
    points
        .into_iter()
        .enumerate()
        .map(|(file_id, pts)| {
            // a wild fit from a handful of points is worse than none
            crate::ml::retention_alignment::fit_alignment(file_id, max_rt[file_id], pts, method, MIN_ALIGNMENT_POINTS, Some((0.5, 2.0)))
        })
        .collect()
}

/// One isotope of one charge state of one channel of a species
#[derive(Copy, Clone)]
struct Range {
    mz_lo: f32,
    mz_hi: f32,
    rt: f32,
    mobility_lo: f32,
    mobility_hi: f32,
    species: usize,
    channel: usize,
    isotope: usize,
}

/// The ranges `ranges` (sorted by `mz_lo`, at most `max_width` wide) that
/// hold the centroid `mass` at 1/K0 `mobility`
fn hits<'a>(ranges: &'a [Range], max_width: f32, mass: f32, mobility: Option<f32>) -> impl Iterator<Item = &'a Range> + 'a {
    let end = ranges.partition_point(|r| r.mz_lo <= mass);
    ranges[..end]
        .iter()
        .rev()
        .take_while(move |r| r.mz_lo >= mass - max_width)
        .filter(move |r| mass <= r.mz_hi && !mobility.is_some_and(|x| x < r.mobility_lo || x > r.mobility_hi))
}

/// Per (species, run and channel): scans and summed intensity of each isotope
#[derive(Clone, Default)]
struct Seen {
    scans: [u32; N_ISOTOPES],
    intensity: [f64; N_ISOTOPES],
}

/// Quantify every identified species in all channels. Each species is traced
/// at every precursor charge (or its own, [`Identified::charge`]) and the
/// first isotopes of each channel's mass, around the (aligned) retention time
/// of its best identification, in every run (FAIMS runs: at the voltages it
/// was identified at); all channels and runs are integrated over one peak, the
/// weaker channels by their robust ratio to a run's most intense one
/// ([`robust_areas`]), and a weaker channel whose trace correlates less than
/// `min_channel_correlation` with the most intense one's is left out of that
/// run. `channel_rt`: each channel's retention time relative to the first
/// (minutes; empty: they co-elute, as SILAC labels do). A deuterated label
/// (an isotope-labelled linker's heavy form) elutes earlier: its channel is
/// traced at that offset, so that all channels share the peak. With
/// `details`, each channel's scans, isotopes,
/// apex, envelope divergence and the channels' correlations are measured too
/// (a second pass over the MS1 spectra), and a channel keeps its intensity in
/// a run only where its own peak passes [`ChannelPeak::passes`].
pub fn quantify(
    ids: &[Identified],
    lfq: &LfqSettings,
    ms1: &[ProcessedSpectrum],
    n_files: usize,
    precursor_charge: (u8, u8),
    details: bool,
    channel_rt: &[f32],
) -> Vec<SilacQuant> {
    if ids.is_empty() || ms1.is_empty() || n_files == 0 {
        return Vec::new();
    }
    let n_ch = ids[0].masses.len();
    let mut order: Vec<usize> = (0..ids.len()).filter(|&i| ids[i].masses.len() == n_ch).collect();
    order.sort_by(|&a, &b| ids[b].score.total_cmp(&ids[a].score));
    let mut index: HashMap<&str, usize> = HashMap::new();
    let mut species: Vec<Vec<usize>> = Vec::new();
    for i in order {
        let slot = *index.entry(ids[i].key.as_str()).or_insert_with(|| {
            species.push(Vec::new());
            species.len() - 1
        });
        species[slot].push(i);
    }
    // each channel in the first one's time (deuterated labels elute earlier)
    let offset = |c: u8| channel_rt.get(c as usize).copied().unwrap_or(0.0);
    let alignments = align(ids, &species, ms1, n_files, lfq.alignment, &offset);
    // FAIMS: each species at the voltages it was identified at (in any run;
    // none known: every MS1 scan, as without FAIMS)
    let voltages: Vec<HashSet<i32>> = species
        .iter()
        .map(|members| members.iter().filter_map(|&i| voltage_key(ids[i].faims_cv)).collect())
        .collect();
    let traced_by_voltage = voltages.iter().filter(|v| !v.is_empty()).count();
    if traced_by_voltage > 0 {
        let mut all: Vec<i32> = voltages.iter().flatten().copied().collect::<HashSet<_>>().into_iter().collect();
        all.sort_unstable();
        let shown: Vec<String> = all.iter().map(|&v| format!("{}", v as f32 / 100.0)).collect();
        log::info!(
            "SILAC: FAIMS: {traced_by_voltage} of {} species traced at the compensation voltages they were identified at ({} V)",
            species.len(),
            shown.join(", ")
        );
    }
    let at_voltage = |s: usize, cv: Option<i32>| match cv {
        Some(v) => voltages[s].is_empty() || voltages[s].contains(&v),
        None => true,
    };

    let ppm = Tolerance::Ppm(-lfq.ppm_tolerance, lfq.ppm_tolerance);
    let mut ranges = Vec::new();
    for (s, members) in species.iter().enumerate() {
        let reference = &ids[members[0]];
        let rt = aligned(&alignments[reference.file_id], reference.rt - offset(reference.channel));
        let (mobility_lo, mobility_hi) = if reference.ims > 0.0 {
            Tolerance::Pct(-lfq.mobility_pct_tolerance, lfq.mobility_pct_tolerance).bounds(reference.ims)
        } else {
            (f32::MIN, f32::MAX)
        };
        let charges = match reference.charge {
            Some(z) => z.max(1)..=z.max(1),
            None => precursor_charge.0.max(1)..=precursor_charge.1.max(1),
        };
        for (channel, &mass) in reference.masses.iter().enumerate() {
            // a channel that labels none of the species' sites looks like
            // light: it has no intensity of its own
            if channel > 0 && (mass - reference.masses[0]).abs() < 1e-6 {
                continue;
            }
            for charge in charges.clone() {
                for isotope in 0..N_ISOTOPES {
                    let mz = (mass + isotope as f32 * NEUTRON) / charge as f32;
                    let (mz_lo, mz_hi) = ppm.bounds(mz);
                    ranges.push(Range { mz_lo, mz_hi, rt, mobility_lo, mobility_hi, species: s, channel, isotope });
                }
            }
        }
    }
    ranges.sort_by(|a, b| a.mz_lo.total_cmp(&b.mz_lo));
    let max_width = ranges.iter().map(|r| r.mz_hi - r.mz_lo).fold(0.0, f32::max);

    log::info!("SILAC: tracing {} species in {} channels", species.len(), n_ch);
    // one grid per species; its "files" are (run, channel)
    let grids: DashMap<usize, Grid, fnv::FnvBuildHasher> = DashMap::default();
    ms1.par_iter().for_each(|spectrum| {
        let Some(a) = alignments.get(spectrum.file_id) else { return };
        // the scan's time in each channel's frame
        let rts: Vec<f32> = (0..n_ch).map(|c| aligned(a, spectrum.scan_start_time - offset(c as u8))).collect();
        let cv = voltage_key(spectrum.faims_cv);
        for (k, (&mass, &intensity)) in spectrum.masses.iter().zip(spectrum.intensities.iter()).enumerate() {
            let mobility = spectrum.mobilities.get(k).copied();
            for r in hits(&ranges, max_width, mass, mobility) {
                let rt = rts[r.channel];
                if (rt - r.rt).abs() > RT_TOL || !at_voltage(r.species, cv) {
                    continue;
                }
                let reference = &ids[species[r.species][0]];
                grids
                    .entry(r.species)
                    .or_insert_with(|| {
                        Grid::centered(
                            r.rt,
                            reference.file_id * n_ch + reference.channel as usize,
                            RT_TOL,
                            reference.envelope,
                            n_files * n_ch,
                            GRID_SIZE,
                        )
                    })
                    .add_entry(rt, r.isotope, spectrum.file_id * n_ch + r.channel, intensity);
            }
        }
    });

    let n_pairs = n_ch * n_ch.saturating_sub(1) / 2;
    let min_correlation = (lfq.min_channel_correlation > -1.0).then_some(lfq.min_channel_correlation as f64);
    let mut found: Vec<(usize, SilacQuant)> = grids
        .into_par_iter()
        .filter_map(|(s, mut grid)| {
            let mut traces = grid.summarize_traces();
            // a run's channels co-elute: one time warp for all of them
            let (peak, flat) = traces.integrate_grouped(lfq, n_ch)?;
            let overlap = overlapped(&ids[species[s][0]].masses, lfq.ppm_tolerance);
            let mut flat = robust_areas(&grid, &traces, n_ch, &overlap).unwrap_or(flat);
            // co-eluting channels rise and fall together: a weaker channel
            // whose trace does not follow the run's strongest one is another
            // ion (or noise), and is not quantified in that run
            // (`min_channel_correlation`)
            if let (Some(m), Some((left, right))) = (min_correlation, traces.window) {
                for run in 0..n_files {
                    let row = |c: usize| run * n_ch + c;
                    let Some(best) = (0..n_ch).max_by(|&a, &b| flat[row(a)].total_cmp(&flat[row(b)])) else { continue };
                    let weaker: Vec<usize> = (0..n_ch).filter(|&c| c != best && flat[row(c)] > 0.0).collect();
                    for c in weaker {
                        let x = &traces.dot_product.row_slice(row(c))[left..=right];
                        let y = &traces.dot_product.row_slice(row(best))[left..=right];
                        if !crate::ms1quant::trace::pearson(x, y).is_some_and(|r| r >= m) {
                            flat[row(c)] = 0.0;
                        }
                    }
                }
            }
            let areas = flat.chunks(n_ch).map(|c| c.to_vec()).collect();
            let mut correlations = Vec::new();
            if let (true, Some((left, right))) = (details, traces.window) {
                for run in 0..n_files {
                    let mut pairs = vec![f32::NAN; n_pairs];
                    for a in 0..n_ch {
                        for b in a + 1..n_ch {
                            let x = &traces.dot_product.row_slice(run * n_ch + a)[left..=right];
                            let y = &traces.dot_product.row_slice(run * n_ch + b)[left..=right];
                            if let Some(r) = crate::ms1quant::trace::pearson(x, y) {
                                pairs[pair_index(a, b, n_ch)] = r as f32;
                            }
                        }
                    }
                    correlations.push(pairs);
                }
            }
            Some((s, SilacQuant { identifications: species[s].clone(), peak, areas, channels: Vec::new(), correlations }))
        })
        .collect();

    if details && !found.is_empty() {
        // each channel's own view of the peak: a second pass over MS1, within
        // the peak's bounds in every (run, channel)
        let at: HashMap<usize, usize> = found.iter().enumerate().map(|(k, (s, _))| (*s, k)).collect();
        let half_bin = RT_TOL / GRID_SIZE as f32;
        let seen: Vec<Mutex<Vec<Seen>>> = found.iter().map(|_| Mutex::new(vec![Seen::default(); n_files * n_ch])).collect();
        ms1.par_iter().for_each(|spectrum| {
            let Some(a) = alignments.get(spectrum.file_id) else { return };
            let rts: Vec<f32> = (0..n_ch).map(|c| aligned(a, spectrum.scan_start_time - offset(c as u8))).collect();
            let cv = voltage_key(spectrum.faims_cv);
            let mut here: Vec<(usize, usize, usize, f32)> = Vec::new();
            for (k, (&mass, &intensity)) in spectrum.masses.iter().zip(spectrum.intensities.iter()).enumerate() {
                let mobility = spectrum.mobilities.get(k).copied();
                for r in hits(&ranges, max_width, mass, mobility) {
                    if !at_voltage(r.species, cv) {
                        continue;
                    }
                    let Some(&f) = at.get(&r.species) else { continue };
                    let slot = spectrum.file_id * n_ch + r.channel;
                    let Some(bounds) = found[f].1.peak.files.get(slot) else { continue };
                    let rt = rts[r.channel];
                    if rt < bounds.start_rt - half_bin || rt > bounds.end_rt + half_bin {
                        continue;
                    }
                    here.push((f, slot, r.isotope, intensity));
                }
            }
            // a scan counts once per species, run, channel and isotope
            here.sort_by_key(|h| (h.0, h.1, h.2));
            let mut i = 0;
            while i < here.len() {
                let (f, slot, isotope, _) = here[i];
                let mut sum = 0.0f64;
                while i < here.len() && (here[i].0, here[i].1, here[i].2) == (f, slot, isotope) {
                    sum += here[i].3 as f64;
                    i += 1;
                }
                let mut acc = seen[f].lock().unwrap();
                acc[slot].scans[isotope] += 1;
                acc[slot].intensity[isotope] += sum;
            }
        });
        for (k, (s, quant)) in found.iter_mut().enumerate() {
            let envelope = ids[species[*s][0]].envelope;
            let acc = seen[k].lock().unwrap();
            quant.channels = (0..n_files)
                .map(|run| {
                    (0..n_ch)
                        .map(|ch| {
                            let slot = run * n_ch + ch;
                            let v = &acc[slot];
                            let total: f64 = v.intensity.iter().sum();
                            let (angle, kl) = match total > 0.0 {
                                true => crate::ms1quant::trace::envelope_agreement(&v.intensity, &envelope),
                                false => (0.0, f64::NAN),
                            };
                            ChannelPeak {
                                scans: v.scans[0],
                                isotopes: v.scans.iter().filter(|&&n| n > 0).count() as u8,
                                apex_rt: match total > 0.0 {
                                    true => alignments[run].inverse(quant.peak.files[slot].apex_rt) + offset(ch as u8),
                                    false => f32::NAN,
                                },
                                kl,
                                spectral_angle: angle,
                            }
                        })
                        .collect()
                })
                .collect();
            // each channel's own peak must be a peak: IonQuant's feature
            // criteria (min scans, min isotopes) and XNova's min spectral angle
            for (run, peaks) in quant.channels.iter().enumerate() {
                for (ch, peak) in peaks.iter().enumerate() {
                    if !peak.passes(lfq) {
                        quant.areas[run][ch] = 0.0;
                    }
                }
            }
        }
    }

    let mut found: Vec<SilacQuant> = found.into_iter().map(|(_, q)| q).collect();
    found.sort_by(|a, b| b.peak.score.total_cmp(&a.peak.score));
    found
}

/// Re-quantify off (IonQuant's `--requantify 0`): each species keeps its
/// intensity (and details) only in the runs and channels it was identified
/// in itself; the others are left at 0
pub fn keep_identified(quants: &mut [SilacQuant], ids: &[Identified]) {
    for q in quants {
        let own: HashSet<(usize, usize)> =
            q.identifications.iter().map(|&i| (ids[i].file_id, ids[i].channel as usize)).collect();
        let n_ch = q.areas.first().map_or(0, Vec::len);
        for (run, areas) in q.areas.iter_mut().enumerate() {
            for (c, area) in areas.iter_mut().enumerate() {
                if own.contains(&(run, c)) {
                    continue;
                }
                *area = 0.0;
                if let Some(peak) = q.channels.get_mut(run).and_then(|r| r.get_mut(c)) {
                    *peak = ChannelPeak::default();
                }
                if let Some(pairs) = q.correlations.get_mut(run) {
                    for other in 0..n_ch {
                        if other != c {
                            if let Some(x) = pairs.get_mut(pair_index(c.min(other), c.max(other), n_ch)) {
                                *x = f32::NAN;
                            }
                        }
                    }
                }
            }
        }
    }
}

/// `a / b`, or `None` when either is missing
pub fn ratio(a: f64, b: f64) -> Option<f64> {
    (a > 0.0 && b > 0.0).then(|| a / b)
}

/// Median of the ratios (in log space, the same for an odd count)
pub fn median_ratio(ratios: &mut [f64]) -> Option<f64> {
    if ratios.is_empty() {
        return None;
    }
    ratios.sort_by(f64::total_cmp);
    let n = ratios.len();
    Some(if n % 2 == 1 {
        ratios[n / 2]
    } else {
        // geometric mean of the middle two (symmetric for H/L and L/H)
        (ratios[n / 2 - 1] * ratios[n / 2]).sqrt()
    })
}

/// IonQuant's normalization of label log-ratios (its changelog, 1.5.5): the
/// median of the log2 ratios within [-log2 1.5, log2 1.5], to be taken off
/// every ratio; 0 when none is in that range
pub fn centre(log2_ratios: &[f64]) -> f64 {
    let bound = 1.5f64.log2();
    let mut inside: Vec<f64> = log2_ratios.iter().copied().filter(|x| x.is_finite() && x.abs() <= bound).collect();
    if inside.is_empty() {
        return 0.0;
    }
    inside.sort_by(f64::total_cmp);
    let n = inside.len();
    if n % 2 == 1 {
        inside[n / 2]
    } else {
        (inside[n / 2 - 1] + inside[n / 2]) / 2.0
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::database::Builder;

    fn duplex() -> SilacSettings {
        SilacSettings {
            channels: vec![SilacChannel {
                name: "heavy".into(),
                labels: [("K".to_string(), 8.014199), ("R".to_string(), 10.008269)].into(),
            }],
            mixed_crosslinks: false,
            ..Default::default()
        }
    }

    /// Dimethyl triplex: light on every K and N-terminus (static), medium and
    /// heavy as combined modifications of the full label masses; a blocked
    /// (acetylated) protein N-terminus stays unlabelled
    #[test]
    fn dimethyl_channels() {
        let dimethyl = SilacSettings::dimethyl(true, true);
        assert!(dimethyl.validate().is_ok());
        let mut partial = dimethyl.clone();
        partial.channels[0].labels.remove(NTERM);
        assert!(partial.validate().is_err(), "a channel must label every light site");
        let mut same = dimethyl.clone();
        same.channels[0].labels.insert("K".into(), DIMETHYL_LIGHT);
        assert!(same.validate().is_err(), "a channel label equal to light");

        let builder: Builder = serde_json::from_value(serde_json::json!({
            "fasta": "none",
            "static_mods": {"C": 57.021465},
            "variable_mods": {"[": [42.010565]},
            "silac": serde_json::to_value(&dimethyl).unwrap(),
        }))
        .unwrap();
        let params = builder.make_parameters().unwrap();
        let labels = params.labels.clone().unwrap();
        assert_eq!(labels.names, ["light", "medium", "heavy"]);
        let fasta = crate::fasta::Fasta::parse(">p\nMACDKEFGHRLMNPQRSTWYAG\n".into(), "rev_", false);
        let peptides = params.digest(&fasta);
        let show = |p: &Peptide| p.display(&params.modifications.registry).to_string();
        let names: Vec<String> = peptides.iter().map(show).collect();
        let find = |name: &str| peptides.iter().find(|p| show(p) == name).unwrap_or_else(|| panic!("{name} in {names:?}"));
        // no K: only the N-terminus is labelled, by name
        let light = find("[UNIMOD:36]-EFGHR");
        let medium = find("[UNIMOD:199]-EFGHR");
        let heavy = find("[UNIMOD:330]-EFGHR");
        assert!((medium.monoisotopic - light.monoisotopic - (DIMETHYL_MEDIUM - DIMETHYL_LIGHT)).abs() < 1e-3);
        assert!((heavy.monoisotopic - light.monoisotopic - (DIMETHYL_HEAVY - DIMETHYL_LIGHT)).abs() < 1e-3);
        assert_eq!(labels.channel(light), Some(0));
        assert_eq!(labels.channel(medium), Some(1));
        assert_eq!(labels.channel(heavy), Some(2));
        assert_eq!(show(&labels.unlabel(heavy)), show(light));
        assert!((labels.unlabel(heavy).monoisotopic - light.monoisotopic).abs() < 1e-3);
        assert!((labels.shift(light, 2) - (DIMETHYL_HEAVY - DIMETHYL_LIGHT)).abs() < 1e-4);
        // K and the N-terminus both carry the label
        let mack = peptides
            .iter()
            .filter(|p| p.sequence.as_ref() == b"MACDK" && labels.channel(p) == Some(2))
            .find(|p| p.nterm.is_some_and(|m| (params.modifications.registry.get(m).mass - DIMETHYL_HEAVY).abs() < 1e-3))
            .unwrap_or_else(|| panic!("heavy MACDK in {names:?}"));
        assert!((params.modifications.registry.mass(mack.modifications[4]) - DIMETHYL_HEAVY).abs() < 1e-3);
        assert!((labels.shift(&labels.unlabel(mack), 2) - 2.0 * (DIMETHYL_HEAVY - DIMETHYL_LIGHT)).abs() < 1e-3);
        // acetylated protein N-terminus: blocked, only its K is labelled
        let acetyl = |p: &&Peptide| p.nterm.is_some_and(|m| (params.modifications.registry.get(m).mass - 42.010565).abs() < 1e-3);
        let blocked: Vec<&Peptide> = peptides.iter().filter(|p| p.sequence.as_ref() == b"MACDK").filter(acetyl).collect();
        assert_eq!(blocked.len(), 3, "acetyl-MACDK light, medium, heavy: {names:?}");
        let heavy_blocked = blocked.iter().find(|p| labels.channel(p) == Some(2)).expect("heavy acetyl-MACDK");
        assert!((params.modifications.registry.mass(heavy_blocked.modifications[4]) - DIMETHYL_HEAVY).abs() < 1e-3);
        assert!((labels.shift(&labels.unlabel(heavy_blocked), 2) - (DIMETHYL_HEAVY - DIMETHYL_LIGHT)).abs() < 1e-3);
    }

    #[test]
    fn settings_are_checked() {
        assert!(duplex().validate().is_ok());
        assert!(SilacSettings::default().validate().is_err());
        let mut bad = duplex();
        bad.channels[0].name = "Light".into();
        assert!(bad.validate().is_err());
        let mut bad = duplex();
        bad.channels[0].labels.insert("KR".into(), 1.0);
        assert!(bad.validate().is_err());
        let mut twice = duplex();
        twice.channels.push(SilacChannel { name: "again".into(), ..duplex().channels[0].clone() });
        assert!(twice.validate().is_err(), "two channels with the same labels");
    }

    /// Peptides are generated light and heavy, every K/R labelled; a label on
    /// a modified residue is one combined modification
    #[test]
    fn peptides_in_label_states() {
        let builder: Builder = serde_json::from_value(serde_json::json!({
            "fasta": "none",
            "static_mods": {"C": 57.021465},
            "variable_mods": {"K": [42.010565]},
            "silac": {"channels": [{"name": "heavy", "labels": {"K": 8.014199, "R": 10.008269}}]}
        }))
        .unwrap();
        let params = builder.make_parameters().unwrap();
        let labels = params.labels.clone().unwrap();
        assert_eq!(labels.names, ["light", "heavy"]);
        let fasta = crate::fasta::Fasta::parse(">p\nMACDKEFGHRLMNPQRSTWYAG\n".into(), "rev_", false);
        let peptides = params.digest(&fasta);
        let show = |p: &Peptide| p.display(&params.modifications.registry).to_string();
        let names: Vec<String> = peptides.iter().map(show).collect();
        // ACDK (light, acetyl, heavy, heavy + acetyl) ...
        let light = peptides.iter().find(|p| show(p) == "EFGHR").expect("EFGHR");
        let heavy = peptides.iter().find(|p| show(p) == "EFGHR[UNIMOD:267]").expect("EFGHR heavy");
        assert!((heavy.monoisotopic - light.monoisotopic - 10.008269).abs() < 1e-3);
        assert_eq!(labels.channel(light), Some(0));
        assert_eq!(labels.channel(heavy), Some(1));
        assert_eq!(show(&labels.unlabel(heavy)), "EFGHR");
        assert!((labels.shift(light, 1) - 10.008269).abs() < 1e-4);
        // the acetylated lysine, heavy: one combined modification of both masses
        let acetyl_heavy = peptides
            .iter()
            .find(|p| p.sequence.as_ref() == b"MACDK" && labels.channel(p) == Some(1) && p.modifications[4].is_some_and(|m| {
                (params.modifications.registry.get(m).mass - 50.024764).abs() < 1e-3
            }));
        assert!(acetyl_heavy.is_some(), "{names:?}");
        let acetyl_heavy = acetyl_heavy.unwrap();
        let back = labels.unlabel(acetyl_heavy);
        assert!((params.modifications.registry.mass(back.modifications[4]) - 42.010565).abs() < 1e-4);
        // the protein C-terminal peptide has no K or R: no channel, no heavy copy
        let plain: Vec<&Peptide> = peptides.iter().filter(|p| p.sequence.as_ref() == b"STWYAG").collect();
        assert_eq!(plain.len(), 1, "{names:?}");
        assert_eq!(labels.channel(plain[0]), None);
        assert_eq!(labels.label_ids().len(), 2);
    }

    /// Light and heavy traces at 1 : 2 in MS1 give a heavy / light ratio of 2
    #[test]
    fn ratios_from_ms1() {
        let light_mass = 1500.0f32;
        let heavy_mass = light_mass + 8.014199;
        let charge = 2u8;
        let mut ms1 = Vec::new();
        for scan in 0..200 {
            let rt = scan as f32 * 0.05; // 0-10 min
            let profile = (-((rt - 5.0) / 0.15).powi(2)).exp();
            let mut masses = Vec::new();
            let mut intensities = Vec::new();
            for (mass, scale) in [(light_mass, 1000.0f32), (heavy_mass, 2000.0f32)] {
                for (iso, abundance) in [1.0f32, 0.7, 0.3].iter().enumerate() {
                    // processed MS1 peaks are m/z less a proton
                    masses.push((mass + iso as f32 * NEUTRON) / charge as f32);
                    intensities.push(scale * abundance * profile + 1.0);
                }
            }
            let mut pairs: Vec<(f32, f32)> = masses.into_iter().zip(intensities).collect();
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            ms1.push(ProcessedSpectrum {
                level: 1,
                id: scan.to_string(),
                file_id: 0,
                scan_start_time: rt,
                ion_injection_time: 0.0,
                precursors: Vec::new(),
                masses: pairs.iter().map(|p| p.0).collect(),
                intensities: pairs.iter().map(|p| p.1).collect(),
                charges: vec![1; pairs.len()],
                mobilities: Vec::new(),
                total_ion_current: 0.0,
                markers: 0,
                faims_cv: None,
            });
        }
        let id = Identified {
            key: "PEPTIDEK".into(),
            channel: 0,
            file_id: 0,
            rt: 5.0,
            ims: 0.0,
            score: 30.0,
            masses: vec![light_mass, heavy_mass],
            envelope: [1.0, 0.7, 0.3],
            charge: None,
            faims_cv: None,
        };
        let lfq = LfqSettings { spectral_angle: 0.5, ..Default::default() };
        let found = quantify(std::slice::from_ref(&id), &lfq, &ms1, 1, (charge, charge), false, &[]);
        assert_eq!(found.len(), 1);
        let a = &found[0].areas[0];
        let r = ratio(a[1], a[0]).unwrap();
        assert!((r - 2.0).abs() < 0.1, "heavy / light {r} ({a:?})");
        assert_eq!(median_ratio(&mut [4.0, 1.0]).unwrap(), 2.0);
        assert!(found[0].channels.is_empty() && found[0].correlations.is_empty(), "no details asked for");

        // with details: each channel's scans, isotopes, apex, envelope and
        // the channels' correlation (same profile: 1). The grid spans 1% of
        // the run: a 100-minute run, MS1 scans every 3 s around the peak
        let mut long: Vec<ProcessedSpectrum> = Vec::new();
        for scan in 0..120 {
            let rt = 47.0 + scan as f32 * 0.05;
            let profile = (-((rt - 50.0) / 0.12).powi(2)).exp();
            let mut pairs: Vec<(f32, f32)> = Vec::new();
            for (mass, scale) in [(light_mass, 1000.0f32), (heavy_mass, 2000.0f32)] {
                for (iso, abundance) in [1.0f32, 0.7, 0.3].iter().enumerate() {
                    pairs.push(((mass + iso as f32 * NEUTRON) / charge as f32, scale * abundance * profile + 1.0));
                }
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            long.push(ProcessedSpectrum {
                level: 1,
                id: scan.to_string(),
                file_id: 0,
                scan_start_time: rt,
                ion_injection_time: 0.0,
                precursors: Vec::new(),
                masses: pairs.iter().map(|p| p.0).collect(),
                intensities: pairs.iter().map(|p| p.1).collect(),
                charges: vec![1; pairs.len()],
                mobilities: Vec::new(),
                total_ion_current: 0.0,
                markers: 0,
                faims_cv: None,
            });
        }
        // the run's end
        long.push(ProcessedSpectrum { scan_start_time: 100.0, masses: vec![], intensities: vec![], charges: vec![], ..long[0].clone() });
        let ms1 = long;
        let ion = Identified { charge: Some(charge), rt: 50.0, ..id.clone() };
        let found = quantify(std::slice::from_ref(&ion), &lfq, &ms1, 1, (1, 4), true, &[]);
        assert_eq!(found.len(), 1);
        let a = &found[0].areas[0];
        assert!((ratio(a[1], a[0]).unwrap() - 2.0).abs() < 0.1, "{a:?}");
        let channels = &found[0].channels[0];
        assert_eq!(channels.len(), 2);
        for c in channels {
            assert!(c.passes(&lfq), "{c:?}");
            assert!(c.scans >= 3, "{c:?}");
            assert_eq!(c.isotopes, 3, "{c:?}");
            assert!((c.apex_rt - 50.0).abs() < 0.1, "{c:?}");
            assert!(c.kl.is_finite() && c.kl < 0.01, "{c:?}");
        }
        let r = found[0].correlations[0][pair_index(0, 1, 2)];
        assert!(r > 0.99, "correlation {r}");

        // re-quantify off: only light was identified, so heavy is left out
        let mut kept = found.clone();
        keep_identified(&mut kept, std::slice::from_ref(&ion));
        assert!(kept[0].areas[0][0] > 0.0 && kept[0].areas[0][1] == 0.0, "{:?}", kept[0].areas);
        assert_eq!(kept[0].channels[0][1].scans, 0);
        assert!(kept[0].correlations[0][0].is_nan());
        // a charge that was not traced finds nothing
        let other = Identified { charge: Some(3), ..ion };
        assert!(quantify(&[other], &lfq, &ms1, 1, (1, 4), true, &[]).is_empty());
    }

    /// FAIMS: a species is traced in the MS1 scans of its own voltage. Here
    /// the run alternates -40 V and -60 V; light and heavy (1:2) pass at
    /// -40 V, and at -60 V another ion sits at the heavy m/z
    #[test]
    fn faims_species_are_traced_at_their_voltage() {
        let light_mass = 1500.0f32;
        let heavy_mass = light_mass + 8.014199;
        let charge = 2u8;
        let mut ms1: Vec<ProcessedSpectrum> = Vec::new();
        for scan in 0..240 {
            let rt = 47.0 + scan as f32 * 0.025;
            let cv = if scan % 2 == 0 { -40.0f32 } else { -60.0 };
            let profile = (-((rt - 50.0) / 0.12).powi(2)).exp();
            let present: &[(f32, f32)] = match scan % 2 {
                0 => &[(light_mass, 1000.0), (heavy_mass, 2000.0)],
                _ => &[(heavy_mass, 20000.0)],
            };
            let mut pairs: Vec<(f32, f32)> = Vec::new();
            for &(mass, scale) in present {
                for (iso, abundance) in [1.0f32, 0.7, 0.3].iter().enumerate() {
                    pairs.push(((mass + iso as f32 * NEUTRON) / charge as f32, scale * abundance * profile + 1.0));
                }
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            ms1.push(ProcessedSpectrum {
                level: 1,
                id: scan.to_string(),
                file_id: 0,
                scan_start_time: rt,
                ion_injection_time: 0.0,
                precursors: Vec::new(),
                masses: pairs.iter().map(|p| p.0).collect(),
                intensities: pairs.iter().map(|p| p.1).collect(),
                charges: vec![1; pairs.len()],
                mobilities: Vec::new(),
                total_ion_current: 0.0,
                markers: 0,
                faims_cv: Some(cv),
            });
        }
        // the run's end (the grid spans 1% of the run)
        ms1.push(ProcessedSpectrum { scan_start_time: 100.0, masses: vec![], intensities: vec![], charges: vec![], ..ms1[0].clone() });
        let ion = Identified {
            key: "PEPTIDEK/2".into(),
            channel: 0,
            file_id: 0,
            rt: 50.0,
            ims: 0.0,
            score: 30.0,
            masses: vec![light_mass, heavy_mass],
            envelope: [1.0, 0.7, 0.3],
            charge: Some(charge),
            faims_cv: Some(-40.0),
        };
        let lfq = LfqSettings { spectral_angle: 0.5, ..Default::default() };
        let found = quantify(std::slice::from_ref(&ion), &lfq, &ms1, 1, (1, 4), true, &[]);
        assert_eq!(found.len(), 1);
        let a = &found[0].areas[0];
        let r = ratio(a[1], a[0]).unwrap();
        assert!((r - 2.0).abs() < 0.15, "heavy / light at -40 V: {r} ({a:?})");
        // traced over both voltages (no voltage known), the other ion counts
        let blind = Identified { faims_cv: None, ..ion };
        let found = quantify(&[blind], &lfq, &ms1, 1, (1, 4), true, &[]);
        let a = &found[0].areas[0];
        assert!(ratio(a[1], a[0]).unwrap() > 5.0, "{a:?}");
    }

    /// A d4 label's monoisotopic peak sits on light's fourth isotope; Lys8 /
    /// Arg10 and Lys8 over Lys4 do not overlap at 5 ppm
    #[test]
    fn overlapping_isotopes() {
        let light = 3500.0f32;
        assert_eq!(overlapped(&[light, light + 4.025107], 5.0), vec![false, true]);
        assert_eq!(overlapped(&[light, light + 8.014199], 5.0), vec![false, false]);
        assert_eq!(overlapped(&[1500.0, 1500.0 + 4.025107, 1500.0 + 8.014199], 5.0), vec![false, true, false]);
    }

    /// IonQuant's label notation: residues, n, c and *, masses; read and written
    #[test]
    fn label_notation() {
        let heavy = parse_labels("K8.014199;R10.008269").unwrap();
        assert_eq!(heavy, BTreeMap::from([("K".to_string(), 8.014199), ("R".to_string(), 10.008269)]));
        assert_eq!(format_labels(&heavy), "K8.014199;R10.008269");
        let dimethyl = parse_labels(" Kn28.0313 ; ").unwrap();
        assert_eq!(dimethyl, BTreeMap::from([("K".to_string(), 28.0313), (NTERM.to_string(), 28.0313)]));
        assert_eq!(format_labels(&dimethyl), "Kn28.0313");
        assert_eq!(format_labels(&parse_labels("nK36.07567").unwrap()), "Kn36.07567");
        let oxygen = parse_labels("c4.008491").unwrap();
        assert_eq!(oxygen, BTreeMap::from([(CTERM.to_string(), 4.008491)]));
        assert_eq!(format_labels(&oxygen), "c4.008491");
        assert_eq!(format_labels(&parse_labels("K0;R0").unwrap()), "K0;R0");
        // * labels every residue, a residue of its own wins
        let any = parse_labels("*1;K8").unwrap();
        assert_eq!(any.len(), VALID_AA.len());
        assert_eq!((any["K"], any["A"], any["R"]), (8.0, 1.0, 1.0));
        assert_eq!(format_labels(&parse_labels("*0.5").unwrap()), "*0.5");
        assert_eq!(format_labels(&parse_labels("*0.5;n1").unwrap()), "*0.5;n1");
        assert_eq!(format_labels(&parse_labels("K8;R8;n8").unwrap()), "Kn8;R8");
        assert!(parse_labels("").unwrap().is_empty());
        for bad in ["8.01", "K", "Kx8", "B8", "k8", "K8;K9", "K8.0.1", "*1;*2", "Kinf"] {
            assert!(parse_labels(bad).is_err(), "{bad:?} accepted");
        }
    }

    /// `database.silac` in IonQuant's form reads as XNova's; both forms at once are refused
    #[test]
    fn settings_from_label_strings() {
        let from = |v: serde_json::Value| serde_json::from_value::<SilacSettings>(v);
        let dimethyl = from(serde_json::json!({"light": "Kn28.0313", "medium": "Kn32.056407", "heavy": "Kn36.07567"})).unwrap();
        assert_eq!(dimethyl, SilacSettings::dimethyl(true, true));
        let silac = from(serde_json::json!({"light": "K0;R0", "heavy": "K8.014199;R10.008269"})).unwrap();
        assert_eq!(silac, duplex());
        assert_eq!(SilacSettings::from_labels("K0;R0", "", "K8.014199;R10.008269", false).unwrap(), duplex());
        // a medium channel at mass 0 is no channel
        assert_eq!(from(serde_json::json!({"medium": "K0", "heavy": "K8.014199;R10.008269"})).unwrap(), duplex());
        // XNova's own form reads as before, with n / c / * accepted as sites
        let written = serde_json::to_value(SilacSettings::dimethyl(true, false)).unwrap();
        assert_eq!(from(written).unwrap(), SilacSettings::dimethyl(true, false));
        let maps = from(serde_json::json!({"channels": [{"name": "heavy", "labels": {"K": 8.014199, "c": 4.008491}}]})).unwrap();
        assert_eq!(maps.channels[0].labels.get(CTERM), Some(&4.008491));
        assert!(from(serde_json::json!({"heavy": "K8", "channels": [{"name": "x", "labels": {"R": 10.0}}]})).is_err());
        assert!(from(serde_json::json!({"heavy": "Q8"})).unwrap().validate().is_ok());
        assert!(from(serde_json::json!({"heavy": "K8;X2"})).is_err());
        assert!(from(serde_json::json!({"heavvy": "K8"})).is_err(), "unknown key");
        assert_eq!(dimethyl.labels_of("light").as_deref(), Some("Kn28.0313"));
        assert_eq!(dimethyl.labels_of("heavy").as_deref(), Some("Kn36.07567"));
    }

    /// C-terminal labels (18O): every peptide C-terminus labelled; channel,
    /// light form, shift and label count follow
    #[test]
    fn c_terminal_labels() {
        let builder: Builder = serde_json::from_value(serde_json::json!({
            "fasta": "none",
            "static_mods": {"C": 57.021465},
            "silac": {"heavy": "c4.008491"}
        }))
        .unwrap();
        let params = builder.make_parameters().unwrap();
        let labels = params.labels.clone().unwrap();
        let fasta = crate::fasta::Fasta::parse(">p\nMACDKEFGHRLMNPQRSTWYAG\n".into(), "rev_", false);
        let peptides = params.digest(&fasta);
        let show = |p: &Peptide| p.display(&params.modifications.registry).to_string();
        let light = peptides.iter().find(|p| show(p) == "EFGHR").expect("EFGHR");
        let heavy = peptides
            .iter()
            .find(|p| p.sequence.as_ref() == b"EFGHR" && labels.channel(p) == Some(1))
            .unwrap_or_else(|| panic!("heavy EFGHR in {:?}", peptides.iter().map(show).collect::<Vec<_>>()));
        assert!((heavy.monoisotopic - light.monoisotopic - 4.008491).abs() < 1e-3);
        assert!(heavy.cterm.is_some() && show(heavy).contains("UNIMOD:193"), "{}", show(heavy));
        assert_eq!(labels.channel(light), Some(0));
        assert_eq!(show(&labels.unlabel(heavy)), "EFGHR");
        assert!((labels.shift(light, 1) - 4.008491).abs() < 1e-4);
        assert_eq!(labels.label_count(light), 1);
        // every peptide has a C-terminus: all get a heavy copy
        let plain: Vec<&Peptide> = peptides.iter().filter(|p| p.sequence.as_ref() == b"STWYAG").collect();
        assert_eq!(plain.len(), 2);
    }

    #[test]
    fn pairs_and_centring() {
        let n = 4;
        let mut seen = Vec::new();
        for a in 0..n {
            for b in a + 1..n {
                seen.push(pair_index(a, b, n));
            }
        }
        assert_eq!(seen, (0..6).collect::<Vec<_>>());
        assert_eq!(pair_index(0, 1, 2), 0);
        // only ratios within 1.5-fold count for the median
        assert!((centre(&[0.1, 0.2, 0.3, -3.0, 4.0]) - 0.2).abs() < 1e-12);
        assert_eq!(centre(&[-3.0, 4.0, f64::NAN]), 0.0);
    }

    /// Label counts of SILAC peptides: their K and R
    #[test]
    fn label_counts() {
        let builder: Builder = serde_json::from_value(serde_json::json!({
            "fasta": "none",
            "silac": {"light": "K0;R0", "medium": "K4.025107;R6.020129", "heavy": "K8.014199;R10.008269"}
        }))
        .unwrap();
        let params = builder.make_parameters().unwrap();
        let labels = params.labels.clone().unwrap();
        assert_eq!(labels.names, ["light", "medium", "heavy"]);
        let fasta = crate::fasta::Fasta::parse(">p\nMACDKEFGHRLMNPQRSTWYAG\n".into(), "rev_", true);
        let peptides = params.digest(&fasta);
        let missed = peptides.iter().find(|p| p.sequence.as_ref() == b"EFGHRLMNPQR" && labels.channel(p) == Some(0));
        if let Some(p) = missed {
            assert_eq!(labels.label_count(p), 2);
        }
        let one = peptides.iter().find(|p| p.sequence.as_ref() == b"EFGHR" && labels.channel(p) == Some(0)).unwrap();
        assert_eq!(labels.label_count(one), 1);
        let medium = labels.state(one, 1).unwrap();
        assert!((medium.monoisotopic - one.monoisotopic - 6.020129).abs() < 1e-3);
        assert!(labels.state(one, 3).is_none());
    }
}
