//! The isobaric quantification settings (`quant.tmt_settings`): where the
//! reporter ions are read, TMT-Integrator's options (FragPipe 24's Quant
//! (Isobaric) tab and its config-only keys) and each plex's channel annotation.
//! Unset keys take FragPipe 24's TMT workflow values.

use sage_core::tmt::{Isobaric, QuantLevel};
use sage_core::tmt_integrator::{Aggregation, Analysis, IntegratorSettings, Normalization, Reference};
use serde::{Deserialize, Serialize};

/// What a channel of a plex holds
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChannelRole {
    /// A sample: its name is the reports' column
    #[default]
    Sample,
    /// The bridge (pooled reference) of `Reference sample`, whatever its
    /// name holds; MSstatsTMT's `Norm`
    Bridge,
    /// Left out, as sample `NA`: an empty channel, or a carrier (boost)
    Empty,
}

impl ChannelRole {
    pub fn is_sample(&self) -> bool {
        *self == ChannelRole::Sample
    }
}

/// One channel of a plex: the sample in it (`NA`: left out), and for
/// MSstatsTMT its condition and biological replicate
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ChannelAnnotation {
    /// The channel's name, as the label type gives it (`126`, `127N`)
    pub channel: String,
    pub sample: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub condition: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub replicate: String,
    /// Bridge or empty: the design says so (unset: a sample, the bridge
    /// found by the reference tag in its name, `NA` left out)
    #[serde(default, skip_serializing_if = "ChannelRole::is_sample")]
    pub role: ChannelRole,
}

impl ChannelAnnotation {
    /// Left out of the plex: an empty channel, or sample `NA` or none
    pub fn left_out(&self) -> bool {
        match self.role {
            ChannelRole::Empty => true,
            ChannelRole::Bridge => false,
            ChannelRole::Sample => self.sample.trim().eq_ignore_ascii_case("NA") || self.sample.trim().is_empty(),
        }
    }
}

/// A plex's channels: listed, or in a FragPipe annotation file
/// (`<experiment>_annotation.txt`: one `channel sample` line per channel)
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PlexAnnotation {
    /// The plex: an experiment of `quant.experiments` (all runs are one plex
    /// without them)
    pub plex: String,
    /// Hyperplexing: the SILAC label (`light`, `heavy`) whose channels this
    /// annotates, a sample per channel and label; unset, every label's
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub channels: Vec<ChannelAnnotation>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub annotation: Option<String>,
}

/// The levels reports are written at (`groupby`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum Level {
    Gene,
    Protein,
    Peptide,
    ModifiedPeptide,
    MultiSite,
    SingleSite,
}

impl Level {
    /// TMT-Integrator's report name tag
    pub fn tag(self) -> &'static str {
        match self {
            Level::Gene => "gene",
            Level::Protein => "protein",
            Level::Peptide => "peptide",
            Level::ModifiedPeptide => "modified-peptide",
            Level::MultiSite => "multi-site",
            Level::SingleSite => "single-site",
        }
    }
}

/// The crosslink levels (XNova's own)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum CrosslinkLevel {
    /// The crosslinked peptide pair with its modifications
    Species,
    /// The two linked residues (a unique crosslink)
    ResiduePair,
    /// The two linked proteins
    ProteinPair,
}

impl CrosslinkLevel {
    pub const ALL: [CrosslinkLevel; 3] = [CrosslinkLevel::Species, CrosslinkLevel::ResiduePair, CrosslinkLevel::ProteinPair];

    pub fn tag(self) -> &'static str {
        match self {
            CrosslinkLevel::Species => "crosslink-species",
            CrosslinkLevel::ResiduePair => "crosslink-residue-pair",
            CrosslinkLevel::ProteinPair => "crosslink-protein-pair",
        }
    }
}

/// A list setting given as one value, a list, or `"all"`
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum OneOrMany<T> {
    One(T),
    Many(Vec<T>),
    All(String),
}

#[derive(Serialize, Deserialize, Debug, Default, Clone)]
pub struct TmtOptions {
    /// 2 or 3 (XNova 2.6 and earlier; `quant_level` replaces it)
    pub level: Option<u8>,
    pub quant_level: Option<QuantLevel>,
    /// Reporter signal-to-noise instead of intensities
    pub sn: Option<bool>,
    /// Reporter tolerance, ppm
    pub tolerance: Option<f32>,
    /// Reporter m/z, one per channel: for label types without built-in masses,
    /// or to replace them
    pub reporter_mz: Option<Vec<f64>>,
    /// Run TMT-Integrator's steps (`tmt-report/`); off: tmt.tsv only
    pub integrator: Option<bool>,
    pub reference: Option<Reference>,
    pub ref_tag: Option<String>,
    pub ref_d_tag: Option<String>,
    pub group_by: Option<OneOrMany<Level>>,
    pub normalization: Option<OneOrMany<Normalization>>,
    pub log2: Option<bool>,
    pub msstats: Option<bool>,
    pub mod_tag: Option<String>,
    pub min_site_probability: Option<f32>,
    pub unique_gene: Option<u8>,
    /// Unique peptides only (else unique and razor)
    pub unique_peptides: Option<bool>,
    pub min_probability: Option<f32>,
    pub min_purity: Option<f32>,
    pub min_percent: Option<f32>,
    pub min_resolution: Option<f32>,
    pub min_snr: Option<f32>,
    pub min_best_probability: Option<f32>,
    pub min_ntt: Option<u8>,
    pub aggregation: Option<Aggregation>,
    pub best_psm: Option<bool>,
    pub psm_norm: Option<bool>,
    pub allow_overlabel: Option<bool>,
    pub allow_unlabeled: Option<bool>,
    pub outlier_removal: Option<bool>,
    /// Accession prefixes left out (`sp|,tr|`); `none`
    pub exclude_proteins: Option<String>,
    /// Reference intensity from MS1 (else MS2)
    pub ms1_intensity: Option<bool>,
    pub print_ref_intensity: Option<bool>,
    pub analysis: Option<Analysis>,
    pub crosslink_levels: Option<OneOrMany<CrosslinkLevel>>,
    /// Crosslinks normalized with the linear search's protein medians of the
    /// same plex (MD, GN)
    pub crosslink_linear_normalization: Option<bool>,
    pub plexes: Option<Vec<PlexAnnotation>>,
}

#[derive(Clone, Serialize, Debug, PartialEq)]
pub struct TmtSettings {
    pub level: u8,
    pub quant_level: QuantLevel,
    pub sn: bool,
    pub tolerance: f32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reporter_mz: Option<Vec<f64>>,
    pub integrator: bool,
    pub reference: Reference,
    pub ref_tag: String,
    pub ref_d_tag: String,
    pub group_by: Vec<Level>,
    pub normalization: Vec<Normalization>,
    pub log2: bool,
    pub msstats: bool,
    pub mod_tag: String,
    pub min_site_probability: f32,
    pub unique_gene: u8,
    pub unique_peptides: bool,
    pub min_probability: f32,
    pub min_purity: f32,
    pub min_percent: f32,
    pub min_resolution: f32,
    pub min_snr: f32,
    pub min_best_probability: f32,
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
    pub crosslink_levels: Vec<CrosslinkLevel>,
    pub crosslink_linear_normalization: bool,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub plexes: Vec<PlexAnnotation>,
}

impl Default for TmtSettings {
    /// FragPipe 24's TMT workflows (`TMT10.workflow`), and XNova's level 3 of
    /// old
    fn default() -> Self {
        let i = IntegratorSettings::default();
        Self {
            level: 3,
            quant_level: QuantLevel::Ms3,
            sn: false,
            tolerance: 20.0,
            reporter_mz: None,
            integrator: true,
            reference: i.reference,
            ref_tag: "Bridge".into(),
            ref_d_tag: "Pool".into(),
            group_by: vec![Level::Gene, Level::Protein, Level::Peptide, Level::ModifiedPeptide],
            normalization: vec![Normalization::Md],
            log2: i.log2,
            msstats: false,
            mod_tag: "none".into(),
            min_site_probability: -1.0,
            unique_gene: i.unique_gene,
            unique_peptides: i.unique_only,
            min_probability: i.min_probability,
            min_purity: i.min_purity,
            min_percent: i.min_percent,
            min_resolution: i.min_resolution,
            min_snr: i.min_snr,
            min_best_probability: i.min_best_probability,
            min_ntt: i.min_ntt,
            aggregation: i.aggregation,
            best_psm: i.best_psm,
            psm_norm: i.psm_norm,
            allow_overlabel: i.allow_overlabel,
            allow_unlabeled: i.allow_unlabeled,
            outlier_removal: i.outlier_removal,
            exclude_proteins: "none".into(),
            ms1_intensity: i.ms1_intensity,
            print_ref_intensity: false,
            analysis: i.analysis,
            crosslink_levels: CrosslinkLevel::ALL.to_vec(),
            crosslink_linear_normalization: true,
            plexes: Vec::new(),
        }
    }
}

/// The global levels and, with a modification tag, the site levels
fn all_levels(ptm: bool) -> Vec<Level> {
    if ptm {
        vec![Level::Gene, Level::Protein, Level::Peptide, Level::MultiSite, Level::SingleSite]
    } else {
        vec![Level::Gene, Level::Protein, Level::Peptide, Level::ModifiedPeptide]
    }
}

fn many<T: Clone>(value: Option<OneOrMany<T>>, all: Vec<T>, default: Vec<T>) -> Vec<T> {
    match value {
        None => default,
        Some(OneOrMany::One(x)) => vec![x],
        Some(OneOrMany::Many(v)) if !v.is_empty() => v,
        Some(OneOrMany::Many(_)) => default,
        Some(OneOrMany::All(s)) if s.eq_ignore_ascii_case("all") => all,
        Some(OneOrMany::All(s)) => {
            log::warn!("quant.tmt_settings: \"{s}\" is not a choice (a value, a list or \"all\"); taking the default");
            default
        }
    }
}

impl From<TmtOptions> for TmtSettings {
    fn from(v: TmtOptions) -> Self {
        let d = Self::default();
        let level = v.level.unwrap_or(d.level);
        let quant_level = v.quant_level.unwrap_or_else(|| QuantLevel::from_level(level));
        let mod_tag = v.mod_tag.unwrap_or(d.mod_tag);
        let ptm = !mod_tag.trim().is_empty() && !mod_tag.trim().eq_ignore_ascii_case("none");
        let mut min_site_probability = v.min_site_probability.unwrap_or(d.min_site_probability);
        if ptm && min_site_probability < 0.0 {
            // TMT-Integrator: a modification tag needs site reports
            log::warn!("quant.tmt_settings: mod_tag is set but min_site_probability is below 0; taking 0 (sites as the search placed them)");
            min_site_probability = 0.0;
        }
        let group_by = many(v.group_by, all_levels(ptm), all_levels(ptm));
        let normalization = many(
            v.normalization,
            vec![Normalization::None, Normalization::Md, Normalization::Gn],
            d.normalization.clone(),
        );
        Self {
            level: match quant_level {
                QuantLevel::Ms3 => 3,
                _ => 2,
            },
            quant_level,
            sn: v.sn.unwrap_or(d.sn),
            tolerance: v.tolerance.unwrap_or(d.tolerance),
            reporter_mz: v.reporter_mz,
            integrator: v.integrator.unwrap_or(d.integrator),
            reference: v.reference.unwrap_or(d.reference),
            ref_tag: v.ref_tag.unwrap_or(d.ref_tag),
            ref_d_tag: v.ref_d_tag.unwrap_or(d.ref_d_tag),
            group_by,
            normalization,
            log2: v.log2.unwrap_or(d.log2),
            msstats: v.msstats.unwrap_or(d.msstats),
            mod_tag,
            min_site_probability,
            unique_gene: v.unique_gene.unwrap_or(d.unique_gene).min(2),
            unique_peptides: v.unique_peptides.unwrap_or(d.unique_peptides),
            min_probability: v.min_probability.unwrap_or(d.min_probability),
            min_purity: v.min_purity.unwrap_or(d.min_purity),
            min_percent: v.min_percent.unwrap_or(d.min_percent).clamp(0.0, 1.0),
            min_resolution: v.min_resolution.unwrap_or(d.min_resolution),
            min_snr: v.min_snr.unwrap_or(d.min_snr),
            min_best_probability: v.min_best_probability.unwrap_or(d.min_best_probability),
            min_ntt: v.min_ntt.unwrap_or(d.min_ntt),
            aggregation: v.aggregation.unwrap_or(d.aggregation),
            best_psm: v.best_psm.unwrap_or(d.best_psm),
            psm_norm: v.psm_norm.unwrap_or(d.psm_norm),
            allow_overlabel: v.allow_overlabel.unwrap_or(d.allow_overlabel),
            allow_unlabeled: v.allow_unlabeled.unwrap_or(d.allow_unlabeled),
            outlier_removal: v.outlier_removal.unwrap_or(d.outlier_removal),
            exclude_proteins: v.exclude_proteins.unwrap_or(d.exclude_proteins),
            ms1_intensity: v.ms1_intensity.unwrap_or(d.ms1_intensity),
            print_ref_intensity: v.print_ref_intensity.unwrap_or(d.print_ref_intensity),
            // no reference: the intensities themselves (TMT-Integrator's add_Ref -2)
            analysis: if v.reference == Some(Reference::None) { Analysis::Abundance } else { v.analysis.unwrap_or(d.analysis) },
            crosslink_levels: many(v.crosslink_levels, CrosslinkLevel::ALL.to_vec(), d.crosslink_levels),
            crosslink_linear_normalization: v.crosslink_linear_normalization.unwrap_or(d.crosslink_linear_normalization),
            plexes: v.plexes.unwrap_or_default(),
        }
    }
}

impl TmtSettings {
    /// Steps 1-7's settings
    pub fn integrator(&self) -> IntegratorSettings {
        IntegratorSettings {
            reference: self.reference,
            min_probability: self.min_probability,
            min_purity: self.min_purity,
            min_percent: self.min_percent,
            min_resolution: self.min_resolution,
            min_snr: self.min_snr,
            min_best_probability: self.min_best_probability,
            min_ntt: self.min_ntt,
            unique_only: self.unique_peptides,
            unique_gene: self.unique_gene,
            best_psm: self.best_psm,
            psm_norm: self.psm_norm,
            allow_overlabel: self.allow_overlabel,
            allow_unlabeled: self.allow_unlabeled,
            outlier_removal: self.outlier_removal,
            aggregation: self.aggregation,
            ms1_intensity: self.ms1_intensity,
            log2: self.log2,
            analysis: self.analysis,
        }
    }

    /// A PTM report (`mod_tag` other than `none`)
    pub fn ptm(&self) -> bool {
        let t = self.mod_tag.trim();
        !t.is_empty() && !t.eq_ignore_ascii_case("none")
    }

    /// The modification tag's residues and masses: `S(79.9663),T(79.9663)`
    pub fn mod_tags(&self) -> Vec<(char, f32)> {
        if !self.ptm() {
            return Vec::new();
        }
        self.mod_tag
            .split(',')
            .filter_map(|t| {
                let t = t.trim();
                let open = t.find('(')?;
                let close = t.rfind(')')?;
                let residue = t[..open].trim().chars().next()?;
                let mass: f32 = t[open + 1..close].trim().parse().ok()?;
                Some((residue, mass))
            })
            .collect()
    }

    /// Accession prefixes left out (`none`: none)
    pub fn excluded_prefixes(&self) -> Vec<String> {
        let t = self.exclude_proteins.trim();
        if t.is_empty() || t.eq_ignore_ascii_case("none") {
            return Vec::new();
        }
        t.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()
    }

    /// Each channel's reporter m/z: the settings' or the label type's
    pub fn reporters(&self, isobaric: &Isobaric) -> anyhow::Result<Vec<f64>> {
        let channels = isobaric.channels().len();
        match &self.reporter_mz {
            Some(mz) if mz.len() == channels => Ok(mz.clone()),
            Some(mz) => anyhow::bail!(
                "quant.tmt_settings.reporter_mz has {} values, but {} has {} channels",
                mz.len(),
                isobaric.name(),
                channels
            ),
            None if isobaric.has_masses() => Ok(isobaric.reporter_mz()),
            None => anyhow::bail!(
                "{} has no reporter masses built in: give one m/z per channel ({}) in quant.tmt_settings.reporter_mz",
                isobaric.name(),
                isobaric.channels().join(", ")
            ),
        }
    }
}

/// A FragPipe annotation file: `channel sample` per line (whitespace between;
/// sample `NA`: the channel is not used)
pub fn parse_annotation(text: &str) -> anyhow::Result<Vec<ChannelAnnotation>> {
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim().trim_start_matches('\u{feff}');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        match parts.as_slice() {
            [channel, sample] => out.push(ChannelAnnotation {
                channel: channel.to_string(),
                sample: sample.to_string(),
                ..Default::default()
            }),
            // XNova's own columns: channel, sample, condition, replicate
            [channel, sample, condition] => out.push(ChannelAnnotation {
                channel: channel.to_string(),
                sample: sample.to_string(),
                condition: condition.to_string(),
                ..Default::default()
            }),
            [channel, sample, condition, replicate] => out.push(ChannelAnnotation {
                channel: channel.to_string(),
                sample: sample.to_string(),
                condition: condition.to_string(),
                replicate: replicate.to_string(),
                ..Default::default()
            }),
            _ => anyhow::bail!("line {} of the annotation file is not `channel sample`: {line}", n + 1),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_fragpipes_tmt_workflow() {
        let s: TmtSettings = serde_json::from_str::<TmtOptions>("{}").unwrap().into();
        assert_eq!(s.quant_level, QuantLevel::Ms3);
        assert_eq!(s.reference, Reference::Average);
        assert_eq!(s.normalization, vec![Normalization::Md]);
        assert_eq!(s.group_by, vec![Level::Gene, Level::Protein, Level::Peptide, Level::ModifiedPeptide]);
        assert_eq!((s.min_probability, s.min_purity, s.min_percent, s.min_best_probability), (0.9, 0.5, 0.05, 0.9));
        assert!(s.best_psm && s.outlier_removal && s.allow_overlabel && !s.allow_unlabeled && s.log2 && s.ms1_intensity);
        // XNova 2.6's two keys
        let s: TmtSettings = serde_json::from_str::<TmtOptions>(r#"{"level": 2, "sn": true}"#).unwrap().into();
        assert_eq!((s.quant_level, s.level, s.sn), (QuantLevel::Ms2, 2, true));
    }

    #[test]
    fn lists_take_one_value_many_or_all() {
        let s: TmtSettings = serde_json::from_str::<TmtOptions>(
            r#"{"group_by": "protein", "normalization": "all", "quant_level": "ZoomHr", "reference": "sample"}"#,
        )
        .unwrap()
        .into();
        assert_eq!(s.group_by, vec![Level::Protein]);
        assert_eq!(s.normalization, vec![Normalization::None, Normalization::Md, Normalization::Gn]);
        assert_eq!((s.quant_level, s.reference), (QuantLevel::ZoomHr, Reference::Sample));
        let s: TmtSettings = serde_json::from_str::<TmtOptions>(
            r#"{"normalization": ["SL+IRS", "GN"], "mod_tag": "S(79.9663),T(79.9663),Y(79.9663)"}"#,
        )
        .unwrap()
        .into();
        assert_eq!(s.normalization, vec![Normalization::SlIrs, Normalization::Gn]);
        // a modification tag: site levels, sites as the search placed them
        assert_eq!(s.group_by, vec![Level::Gene, Level::Protein, Level::Peptide, Level::MultiSite, Level::SingleSite]);
        assert_eq!(s.min_site_probability, 0.0);
        assert_eq!(s.mod_tags(), vec![('S', 79.9663), ('T', 79.9663), ('Y', 79.9663)]);
        assert_eq!(TmtSettings { exclude_proteins: "sp|, tr|".into(), ..Default::default() }.excluded_prefixes(), vec!["sp|", "tr|"]);
    }

    #[test]
    fn reporter_masses_come_from_the_label_or_the_settings() {
        let s = TmtSettings::default();
        assert_eq!(s.reporters(&Isobaric::Tmt6).unwrap().len(), 6);
        assert!(s.reporters(&Isobaric::DeAla13).is_err());
        let given = TmtSettings { reporter_mz: Some(vec![597.3, 603.3]), ..Default::default() };
        assert_eq!(given.reporters(&Isobaric::Trp2).unwrap(), vec![597.3, 603.3]);
        assert!(given.reporters(&Isobaric::Tmt6).is_err());
    }

    #[test]
    fn fragpipe_annotation_files() {
        let text = "126 Bridge\n127N  plex1_127N\n\n128C\tNA\n";
        let a = parse_annotation(text).unwrap();
        assert_eq!(a.len(), 3);
        assert_eq!((a[0].channel.as_str(), a[0].sample.as_str()), ("126", "Bridge"));
        assert_eq!(a[2].sample, "NA");
        let a = parse_annotation("126 s1 treated 2").unwrap();
        assert_eq!((a[0].condition.as_str(), a[0].replicate.as_str()), ("treated", "2"));
        assert!(parse_annotation("126").is_err());
    }
}
