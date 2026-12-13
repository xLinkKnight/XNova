//! The Quantification tab's isobaric settings beyond the label type, quant
//! level and S/N: TMT-Integrator's options as FragPipe 24's Quant (Isobaric)
//! tab has them, its config-only keys, XNova's crosslink levels and each
//! plex's channel annotation (`quant.tmt_settings`). The keys and defaults
//! are sage.exe's (`sage_cli::tmt_input`); only values that differ from them
//! are written.

use sage_core::tmt_integrator::{Aggregation, Analysis, Normalization, Reference};
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

/// Report levels: all (FragPipe's -1) or one
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum GroupBy {
    #[default]
    All,
    Gene,
    Protein,
    Peptide,
    ModifiedPeptide,
    MultiSite,
    SingleSite,
}

impl GroupBy {
    pub const ALL: [GroupBy; 7] = [
        GroupBy::All,
        GroupBy::Gene,
        GroupBy::Protein,
        GroupBy::Peptide,
        GroupBy::ModifiedPeptide,
        GroupBy::MultiSite,
        GroupBy::SingleSite,
    ];

    pub fn label(self) -> &'static str {
        match self {
            GroupBy::All => "all levels",
            GroupBy::Gene => "gene",
            GroupBy::Protein => "protein",
            GroupBy::Peptide => "peptide sequence",
            GroupBy::ModifiedPeptide => "modified peptide",
            GroupBy::MultiSite => "multiple PTM sites",
            GroupBy::SingleSite => "single PTM site",
        }
    }
}

/// Step 6: one normalization, or all of None, MD and GN
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormChoice {
    One(Normalization),
    All,
}

impl Default for NormChoice {
    fn default() -> Self {
        NormChoice::One(Normalization::Md)
    }
}

impl NormChoice {
    pub const ALL: [NormChoice; 5] = [
        NormChoice::One(Normalization::None),
        NormChoice::One(Normalization::Md),
        NormChoice::One(Normalization::Gn),
        NormChoice::One(Normalization::SlIrs),
        NormChoice::All,
    ];

    pub fn label(self) -> &'static str {
        match self {
            NormChoice::One(Normalization::None) => "None",
            NormChoice::One(Normalization::Md) => "MD (median centering)",
            NormChoice::One(Normalization::Gn) => "GN (median centering + variance scaling)",
            NormChoice::One(Normalization::SlIrs) => "SL+IRS",
            NormChoice::All => "All (None, MD, GN)",
        }
    }

    fn to_json(self) -> Value {
        match self {
            NormChoice::All => Value::String("all".into()),
            NormChoice::One(n) => serde_json::to_value(n).unwrap_or(Value::Null),
        }
    }

    fn from_json(v: &Value) -> Option<Self> {
        if v.as_str().is_some_and(|s| s.eq_ignore_ascii_case("all")) {
            return Some(NormChoice::All);
        }
        let one = |v: &Value| serde_json::from_value::<Normalization>(v.clone()).ok();
        match v {
            Value::Array(list) if list.len() == 1 => one(&list[0]).map(NormChoice::One),
            Value::Array(list) if list.len() > 1 => Some(NormChoice::All),
            other => one(other).map(NormChoice::One),
        }
    }
}

/// What a channel holds (sage.exe's `role`)
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChannelRole {
    /// A sample
    #[default]
    Sample,
    /// The bridge (pooled reference) of `Reference sample`
    Bridge,
    /// Left out: empty, or a carrier (boost) channel
    Empty,
}

impl ChannelRole {
    pub fn is_sample(&self) -> bool {
        *self == ChannelRole::Sample
    }
}

/// One channel's sample (`NA`: not used), condition, replicate and role
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ChannelAnnotation {
    pub channel: String,
    pub sample: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub condition: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub replicate: String,
    #[serde(default, skip_serializing_if = "ChannelRole::is_sample")]
    pub role: ChannelRole,
}

impl ChannelAnnotation {
    /// Left out of the plex: empty, or sample `NA` or none
    pub fn left_out(&self) -> bool {
        match self.role {
            ChannelRole::Empty => true,
            ChannelRole::Bridge => false,
            ChannelRole::Sample => self.sample.trim().eq_ignore_ascii_case("NA") || self.sample.trim().is_empty(),
        }
    }

    /// Still `<plex>_<channel>`, nothing else said
    pub fn is_unset(&self, plex: &str) -> bool {
        self.role == ChannelRole::Sample
            && self.sample == format!("{plex}_{}", self.channel)
            && self.condition.is_empty()
            && self.replicate.is_empty()
    }
}

/// A plex's channels (as sage.exe's `tmt_settings.plexes`)
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PlexAnnotation {
    pub plex: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub channels: Vec<ChannelAnnotation>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub annotation: Option<String>,
    /// Hyperplexing: the SILAC label whose channels these are (a lane of the
    /// plex); unset, every label's
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

/// A channel of the plex's annotation as sage.exe reports it for SILAC label
/// `label` when the label has none of its own: `<sample>_<label>`,
/// `<condition>_<label>`
fn for_label(mut a: ChannelAnnotation, plex: &str, label: &str) -> ChannelAnnotation {
    if !a.left_out() && !a.is_unset(plex) {
        a.sample = format!("{}_{label}", a.sample);
        if !a.condition.is_empty() {
            a.condition = format!("{}_{label}", a.condition);
        }
    }
    a
}

/// A lane's channel back as the plex's: its label's suffix taken off
fn from_label(mut a: ChannelAnnotation, label: &str) -> ChannelAnnotation {
    let suffix = format!("_{label}");
    if let Some(x) = a.sample.strip_suffix(&suffix) {
        a.sample = x.to_string();
    }
    if let Some(x) = a.condition.strip_suffix(&suffix) {
        a.condition = x.to_string();
    }
    a
}

/// TMT-Integrator's settings, sage.exe's keys
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct IsoSettings {
    /// Reporter tolerance, ppm
    pub tolerance: f64,
    /// Reporter m/z per channel (label types without built-in masses, custom)
    pub reporter_mz: Vec<f64>,
    pub integrator: bool,
    pub reference: Reference,
    pub ref_tag: String,
    pub ref_d_tag: String,
    #[serde(skip)]
    pub group_by: GroupBy,
    #[serde(skip)]
    pub normalization: NormChoice,
    pub log2: bool,
    pub msstats: bool,
    pub mod_tag: String,
    pub min_site_probability: f64,
    pub unique_gene: u8,
    pub unique_peptides: bool,
    pub min_probability: f64,
    pub min_purity: f64,
    pub min_percent: f64,
    pub min_resolution: f64,
    pub min_snr: f64,
    pub min_best_probability: f64,
    pub min_ntt: u8,
    pub aggregation: Aggregation,
    pub best_psm: bool,
    pub psm_norm: bool,
    pub allow_overlabel: bool,
    pub allow_unlabeled: bool,
    pub outlier_removal: bool,
    pub exclude_proteins: String,
    pub ms1_intensity: bool,
    pub print_ref_intensity: bool,
    pub analysis: Analysis,
    /// Crosslinked species, residue pairs, protein pairs
    #[serde(skip)]
    pub crosslink_levels: [bool; 3],
    pub crosslink_linear_normalization: bool,
    #[serde(skip)]
    pub plexes: Vec<PlexAnnotation>,
}

impl Default for IsoSettings {
    /// sage.exe's defaults: FragPipe 24's TMT workflows
    fn default() -> Self {
        Self {
            tolerance: 20.0,
            reporter_mz: Vec::new(),
            integrator: true,
            reference: Reference::Average,
            ref_tag: "Bridge".into(),
            ref_d_tag: "Pool".into(),
            group_by: GroupBy::All,
            normalization: NormChoice::One(Normalization::Md),
            log2: true,
            msstats: false,
            mod_tag: "none".into(),
            min_site_probability: -1.0,
            unique_gene: 0,
            unique_peptides: false,
            min_probability: 0.9,
            min_purity: 0.5,
            min_percent: 0.05,
            min_resolution: 0.0,
            min_snr: 0.0,
            min_best_probability: 0.9,
            min_ntt: 0,
            aggregation: Aggregation::Median,
            best_psm: true,
            psm_norm: false,
            allow_overlabel: true,
            allow_unlabeled: false,
            outlier_removal: true,
            exclude_proteins: "none".into(),
            ms1_intensity: true,
            print_ref_intensity: false,
            analysis: Analysis::Ratio,
            crosslink_levels: [true; 3],
            crosslink_linear_normalization: true,
            plexes: Vec::new(),
        }
    }
}

const CROSSLINK_LEVELS: [&str; 3] = ["species", "residue_pair", "protein_pair"];

/// FragPipe 24's TMT workflows, as presets: name, label type, quant level and
/// what differs from the defaults
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    Tmt10,
    Tmt10Ms3,
    Tmt10Bridge,
    Tmt10Phospho,
    Tmt16,
    Tmt16Ms3,
    Tmt18Astral,
    Tmt35,
    Itraq4,
}

impl Preset {
    pub const ALL: [Preset; 9] = [
        Preset::Tmt10,
        Preset::Tmt10Ms3,
        Preset::Tmt10Bridge,
        Preset::Tmt10Phospho,
        Preset::Tmt16,
        Preset::Tmt16Ms3,
        Preset::Tmt18Astral,
        Preset::Tmt35,
        Preset::Itraq4,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Preset::Tmt10 => "TMT10",
            Preset::Tmt10Ms3 => "TMT10-MS3",
            Preset::Tmt10Bridge => "TMT10-bridge",
            Preset::Tmt10Phospho => "TMT10-phospho",
            Preset::Tmt16 => "TMT16",
            Preset::Tmt16Ms3 => "TMT16-MS3",
            Preset::Tmt18Astral => "TMT18-Astral",
            Preset::Tmt35 => "TMT35",
            Preset::Itraq4 => "iTRAQ4",
        }
    }

    /// The label type, the quant level and the settings (the plexes kept)
    pub fn apply(self, iso: &IsoSettings) -> (crate::settings::Tmt, sage_core::tmt::QuantLevel, IsoSettings) {
        use crate::settings::Tmt;
        use sage_core::tmt::QuantLevel;
        let mut s = IsoSettings { plexes: iso.plexes.clone(), ..IsoSettings::default() };
        let (label, level) = match self {
            Preset::Tmt10 => (Tmt::Tmt10, QuantLevel::Ms2),
            Preset::Tmt10Ms3 => (Tmt::Tmt10, QuantLevel::Ms3),
            Preset::Tmt10Bridge => {
                s.reference = Reference::Sample;
                s.ref_tag = "pool".into();
                s.normalization = NormChoice::All;
                (Tmt::Tmt10, QuantLevel::Ms2)
            }
            Preset::Tmt10Phospho => {
                s.min_probability = 0.5;
                s.min_percent = 0.025;
                s.min_site_probability = 0.75;
                s.mod_tag = "S(79.9663),T(79.9663),Y(79.9663)".into();
                s.ref_tag = "pool".into();
                (Tmt::Tmt10, QuantLevel::Ms2)
            }
            Preset::Tmt16 => (Tmt::Tmt16, QuantLevel::Ms2),
            Preset::Tmt16Ms3 => (Tmt::Tmt16, QuantLevel::Ms3),
            Preset::Tmt18Astral => {
                s.best_psm = false;
                s.min_percent = 0.0;
                s.min_resolution = 45000.0;
                s.min_snr = 1000.0;
                s.normalization = NormChoice::All;
                s.tolerance = 10.0;
                (Tmt::Tmt18, QuantLevel::Ms2)
            }
            Preset::Tmt35 => {
                s.normalization = NormChoice::All;
                (Tmt::Tmt35, QuantLevel::Ms2)
            }
            Preset::Itraq4 => (Tmt::Itraq4, QuantLevel::Ms2),
        };
        (label, level, s)
    }
}

impl IsoSettings {
    /// Write the settings that differ from sage.exe's defaults into
    /// `tmt_settings`
    pub fn write(&self, out: &mut Map<String, Value>) {
        let d = IsoSettings::default();
        let (Ok(Value::Object(mine)), Ok(Value::Object(theirs))) = (serde_json::to_value(self), serde_json::to_value(&d)) else {
            return;
        };
        for (k, v) in mine {
            if k == "reporter_mz" && v.as_array().is_some_and(|a| a.is_empty()) {
                continue;
            }
            if theirs.get(&k) != Some(&v) {
                out.insert(k, v);
            }
        }
        if self.group_by != d.group_by {
            out.insert("group_by".into(), serde_json::to_value(self.group_by).unwrap_or(Value::Null));
        }
        if self.normalization != d.normalization {
            out.insert("normalization".into(), self.normalization.to_json());
        }
        if self.crosslink_levels != d.crosslink_levels && self.crosslink_levels.iter().any(|&x| x) {
            let levels: Vec<Value> = CROSSLINK_LEVELS
                .iter()
                .zip(self.crosslink_levels)
                .filter(|(_, on)| *on)
                .map(|(l, _)| Value::String(l.to_string()))
                .collect();
            out.insert("crosslink_levels".into(), Value::Array(levels));
        }
        let plexes: Vec<Value> = self
            .plexes
            .iter()
            .filter(|p| !p.channels.is_empty() || p.annotation.as_deref().is_some_and(|a| !a.trim().is_empty()))
            .filter_map(|p| serde_json::to_value(p).ok())
            .collect();
        if !plexes.is_empty() {
            out.insert("plexes".into(), Value::Array(plexes));
        }
    }

    /// Read `tmt_settings` (missing keys: the defaults)
    pub fn read(v: Option<&Map<String, Value>>) -> Self {
        let Some(v) = v else { return Self::default() };
        let mut s: IsoSettings = serde_json::from_value(Value::Object(v.clone())).unwrap_or_default();
        if let Some(g) = v.get("group_by") {
            s.group_by = match g {
                Value::String(x) if x.eq_ignore_ascii_case("all") => GroupBy::All,
                Value::Array(list) if list.len() == 1 => serde_json::from_value(list[0].clone()).unwrap_or_default(),
                Value::Array(_) => GroupBy::All,
                other => serde_json::from_value(other.clone()).unwrap_or_default(),
            };
        }
        if let Some(n) = v.get("normalization").and_then(NormChoice::from_json) {
            s.normalization = n;
        }
        if let Some(levels) = v.get("crosslink_levels") {
            let names: Vec<String> = match levels {
                Value::String(x) if x.eq_ignore_ascii_case("all") => CROSSLINK_LEVELS.iter().map(|x| x.to_string()).collect(),
                Value::String(x) => vec![x.clone()],
                Value::Array(list) => list.iter().filter_map(Value::as_str).map(str::to_string).collect(),
                _ => Vec::new(),
            };
            if !names.is_empty() {
                s.crosslink_levels = CROSSLINK_LEVELS.map(|l| names.iter().any(|n| n == l));
            }
        }
        if let Some(Value::Array(list)) = v.get("plexes") {
            s.plexes = list.iter().filter_map(|p| serde_json::from_value(p.clone()).ok()).collect();
        }
        s
    }

    /// The channels of `plex`, as annotated (else `<plex>_<channel>`), for
    /// the GUI's table
    pub fn channels_of(&self, plex: &str, channels: &[String]) -> Vec<ChannelAnnotation> {
        self.lane_of(plex, None, channels)
    }

    /// The entry of `plex`'s lane `label` (none: the plex's own)
    fn entry(&self, plex: &str, label: Option<&str>) -> Option<usize> {
        self.plexes.iter().position(|p| p.plex == plex && p.label.as_deref() == label)
    }

    /// The channels of `plex` for SILAC label `label` (hyperplexing; none:
    /// the plex's): the label's own, else the plex's as sage.exe reports them
    /// for the label
    pub fn lane_of(&self, plex: &str, label: Option<&str>, channels: &[String]) -> Vec<ChannelAnnotation> {
        let own = self.entry(plex, label).map(|at| &self.plexes[at]);
        if let (Some(label), None) = (label, own) {
            return self.lane_of(plex, None, channels).into_iter().map(|a| for_label(a, plex, label)).collect();
        }
        channels
            .iter()
            .map(|c| {
                own.and_then(|p| p.channels.iter().find(|a| a.channel == *c))
                    .cloned()
                    .unwrap_or_else(|| ChannelAnnotation { channel: c.clone(), sample: format!("{plex}_{c}"), ..Default::default() })
            })
            .collect()
    }

    /// Set `plex`'s channels (the GUI's table, or an imported file); a plex
    /// left as it comes is not kept
    pub fn set_channels(&mut self, plex: &str, channels: Vec<ChannelAnnotation>) {
        self.set_lane(plex, None, channels);
    }

    /// Set `plex`'s channels for SILAC label `label` (none: the plex's); a
    /// lane left as it comes is not kept, unless the plex's would stand in
    /// for it
    pub fn set_lane(&mut self, plex: &str, label: Option<&str>, channels: Vec<ChannelAnnotation>) {
        let defaults = channels.iter().all(|a| a.is_unset(plex)) && (label.is_none() || self.entry(plex, None).is_none());
        match self.entry(plex, label) {
            Some(at) if defaults => {
                self.plexes.remove(at);
            }
            Some(at) => self.plexes[at].channels = channels,
            None if !defaults => self.plexes.push(PlexAnnotation {
                plex: plex.to_string(),
                channels,
                annotation: None,
                label: label.map(str::to_string),
            }),
            None => {}
        }
    }

    /// `plex`'s channels as sage.exe reports them: with hyperplexing (the
    /// SILAC labels' names) each label's lane, else the plex's
    pub fn lanes_of(&self, plex: &str, labels: &[String], channels: &[String]) -> Vec<(Option<String>, Vec<ChannelAnnotation>)> {
        if labels.is_empty() {
            return vec![(None, self.lane_of(plex, None, channels))];
        }
        labels.iter().map(|l| (Some(l.clone()), self.lane_of(plex, Some(l), channels))).collect()
    }

    /// Are any channels annotated per SILAC label?
    pub fn has_lanes(&self) -> bool {
        self.plexes.iter().any(|p| p.label.is_some())
    }

    /// A sample per SILAC label: each plex's channels copied to each label's
    /// lane (as sage.exe reports them, `<sample>_<label>`), to be given
    /// samples of their own
    pub fn split_lanes(&mut self, plexes: &[String], labels: &[String], channels: &[String]) {
        for plex in plexes {
            let lanes: Vec<Vec<ChannelAnnotation>> = labels.iter().map(|l| self.lane_of(plex, Some(l), channels)).collect();
            if let Some(at) = self.entry(plex, None) {
                self.plexes.remove(at);
            }
            for (label, rows) in labels.iter().zip(lanes) {
                self.set_lane(plex, Some(label), rows);
            }
        }
    }

    /// Every SILAC label's channels the plex's again: the first label's lane,
    /// its suffix taken off (the other labels' own samples are dropped)
    pub fn merge_lanes(&mut self, plexes: &[String], labels: &[String], channels: &[String]) {
        if let Some(first) = labels.first() {
            for plex in plexes {
                if !self.plexes.iter().any(|p| p.plex == *plex && p.label.is_some()) {
                    continue;
                }
                let rows: Vec<ChannelAnnotation> =
                    self.lane_of(plex, Some(first), channels).into_iter().map(|a| from_label(a, first)).collect();
                self.plexes.retain(|p| !(p.plex == *plex && p.label.is_some()));
                self.set_lane(plex, None, rows);
            }
        }
        self.plexes.retain(|p| p.label.is_none());
    }
}

/// A FragPipe annotation file (`channel sample` per line), or XNova's with
/// condition and replicate after them
pub fn parse_annotation(text: &str) -> Result<Vec<ChannelAnnotation>, String> {
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim().trim_start_matches('\u{feff}');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        let a = |i: usize| parts.get(i).map_or(String::new(), |s| s.to_string());
        if !(2..=4).contains(&parts.len()) {
            return Err(format!("line {} is not `channel sample`: {line}", n + 1));
        }
        out.push(ChannelAnnotation { channel: a(0), sample: a(1), condition: a(2), replicate: a(3), ..Default::default() });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_write_nothing_and_read_back() {
        let mut out = Map::new();
        IsoSettings::default().write(&mut out);
        assert!(out.is_empty(), "{out:?}");
        // sage.exe's defaults are the GUI's
        let cli: sage_core::tmt_integrator::IntegratorSettings = Default::default();
        let d = IsoSettings::default();
        assert_eq!((d.min_probability as f32, d.min_purity as f32, d.min_percent as f32), (cli.min_probability, cli.min_purity, cli.min_percent));
        assert_eq!((d.reference, d.aggregation, d.analysis), (cli.reference, cli.aggregation, cli.analysis));
    }

    #[test]
    fn changed_values_round_trip() {
        let mut s = IsoSettings::default();
        s.reference = Reference::Sample;
        s.ref_tag = "pool".into();
        s.group_by = GroupBy::Protein;
        s.normalization = NormChoice::All;
        s.min_resolution = 45000.0;
        s.crosslink_levels = [true, false, true];
        s.plexes = vec![
            PlexAnnotation {
                plex: "A".into(),
                channels: vec![ChannelAnnotation { channel: "126".into(), sample: "pool".into(), ..Default::default() }],
                annotation: None,
                label: None,
            },
            PlexAnnotation {
                plex: "A".into(),
                channels: vec![ChannelAnnotation { channel: "126".into(), sample: "WT_1".into(), ..Default::default() }],
                annotation: None,
                label: Some("heavy".into()),
            },
        ];
        let mut out = Map::new();
        s.write(&mut out);
        assert_eq!(out["reference"], "sample");
        assert_eq!(out["group_by"], "protein");
        assert_eq!(out["normalization"], "all");
        assert_eq!(out["crosslink_levels"], serde_json::json!(["species", "protein_pair"]));
        assert!(!out.contains_key("min_probability"));
        let back = IsoSettings::read(Some(&out));
        assert_eq!(back, s);
        let mut single = Map::new();
        IsoSettings { normalization: NormChoice::One(Normalization::SlIrs), ..Default::default() }.write(&mut single);
        assert_eq!(single["normalization"], "SL+IRS");
        assert_eq!(IsoSettings::read(Some(&single)).normalization, NormChoice::One(Normalization::SlIrs));
    }

    #[test]
    fn presets_are_fragpipes_workflows() {
        let (label, level, s) = Preset::Tmt18Astral.apply(&IsoSettings::default());
        assert_eq!(label, crate::settings::Tmt::Tmt18);
        assert_eq!(level, sage_core::tmt::QuantLevel::Ms2);
        assert_eq!((s.min_resolution, s.min_snr, s.tolerance, s.best_psm, s.min_percent), (45000.0, 1000.0, 10.0, false, 0.0));
        let (_, level, s) = Preset::Tmt10Ms3.apply(&IsoSettings::default());
        assert_eq!(level, sage_core::tmt::QuantLevel::Ms3);
        assert_eq!(s, IsoSettings::default());
        let (_, _, s) = Preset::Tmt10Bridge.apply(&IsoSettings::default());
        assert_eq!((s.reference, s.ref_tag.as_str()), (Reference::Sample, "pool"));
    }

    #[test]
    fn annotation_files_and_tables() {
        let a = parse_annotation("126 Bridge\n127N  s1\n\n128C NA\n").unwrap();
        assert_eq!(a.len(), 3);
        assert!(parse_annotation("126").is_err());
        let mut s = IsoSettings::default();
        let channels: Vec<String> = ["126", "127N"].iter().map(|x| x.to_string()).collect();
        let shown = s.channels_of("p1", &channels);
        assert_eq!(shown[1].sample, "p1_127N");
        // the defaults are not stored
        s.set_channels("p1", shown.clone());
        assert!(s.plexes.is_empty());
        let mut edited = shown;
        edited[0].sample = "Bridge".into();
        s.set_channels("p1", edited);
        assert_eq!(s.channels_of("p1", &channels)[0].sample, "Bridge");
    }

    #[test]
    fn lanes_are_split_per_label_edited_and_merged_back() {
        let channels: Vec<String> = ["126", "127N", "127C"].iter().map(|x| x.to_string()).collect();
        let labels: Vec<String> = vec!["light".into(), "heavy".into()];
        let plexes = vec!["p1".to_string()];
        let mut s = IsoSettings::default();
        let mut rows = s.channels_of("p1", &channels);
        rows[0] = ChannelAnnotation { channel: "126".into(), sample: "Ctrl_1".into(), condition: "Ctrl".into(), replicate: "1".into(), ..Default::default() };
        rows[2] = ChannelAnnotation { channel: "127C".into(), sample: "NA".into(), role: ChannelRole::Empty, ..Default::default() };
        s.set_channels("p1", rows);
        // a label without channels of its own: the plex's, as reported for it
        let heavy = s.lane_of("p1", Some("heavy"), &channels);
        assert_eq!((heavy[0].sample.as_str(), heavy[0].condition.as_str()), ("Ctrl_1_heavy", "Ctrl_heavy"));
        assert!(heavy[1].is_unset("p1") && heavy[2].left_out());
        // split: a lane per label, the plex's own gone
        s.split_lanes(&plexes, &labels, &channels);
        assert!(s.has_lanes() && s.entry("p1", None).is_none());
        assert_eq!(s.lane_of("p1", Some("light"), &channels)[0].sample, "Ctrl_1_light");
        let mut heavy = s.lane_of("p1", Some("heavy"), &channels);
        heavy[0] = ChannelAnnotation { channel: "126".into(), sample: "KO_1".into(), condition: "KO".into(), replicate: "1".into(), ..Default::default() };
        s.set_lane("p1", Some("heavy"), heavy);
        assert_eq!(s.lane_of("p1", Some("heavy"), &channels)[0].sample, "KO_1");
        // a lane cleared is not kept: nothing of the plex's stands in for it
        let cleared: Vec<ChannelAnnotation> =
            channels.iter().map(|c| ChannelAnnotation { channel: c.clone(), sample: format!("p1_{c}"), ..Default::default() }).collect();
        s.set_lane("p1", Some("light"), cleared);
        assert!(s.entry("p1", Some("light")).is_none());
        assert!(s.lane_of("p1", Some("light"), &channels).iter().all(|a| a.is_unset("p1")));
        // merged: the first label's lane, its suffix off
        s.set_lane("p1", Some("light"), vec![ChannelAnnotation { channel: "126".into(), sample: "Ctrl_1_light".into(), condition: "Ctrl_light".into(), replicate: "1".into(), ..Default::default() }]);
        s.merge_lanes(&plexes, &labels, &channels);
        assert!(!s.has_lanes());
        let back = s.channels_of("p1", &channels);
        assert_eq!((back[0].sample.as_str(), back[0].condition.as_str()), ("Ctrl_1", "Ctrl"));
    }
}
