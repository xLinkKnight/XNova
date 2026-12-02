//! Target-decoy figures of a crosslink search, as crosslink papers show them,
//! drawn from `crosslinks.sage.tsv` into the results folder's [`FOLDER`]:
//!
//! * `fdr_scores`: in each FDR group (XNova counts each kind of match apart:
//!   inter-protein, intra-protein, homomeric, loop-links and multivalent,
//!   and the same again for precursors of guessed charge), the rank-1
//!   matches' FDR score, the score the FDR ranks them by, as histograms of
//!   targets, target-decoy and decoy-decoy matches on a log count axis, with
//!   the score where the group's matches reach 1% CSM FDR;
//! * `fdr_crosslinks`: the unique target crosslinks accepted (CSM and
//!   crosslink q-value) as the FDR goes from 0 to 10%, one line per kind; at
//!   1%, the High rows of `crosslinks_unique.csv`;
//! * `fdr_entrapment`, for searches with entrapment proteins: the false share
//!   the entrapment proteins estimate against the reported CSM FDR, counted
//!   as the log's entrapment table counts it.
//!
//! Each figure as SVG, PDF and PNG (300 dpi), and its numbers as a TSV.

use super::figure;
use super::mobiligram::Class;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write;
use std::path::{Path, PathBuf};

/// Folder of a results folder the figures go to
pub const FOLDER: &str = "fdr";
const UNITS_PER_IN: f64 = 150.0;
const WIDTH_IN: f64 = 7.0;
const W: f64 = WIDTH_IN * UNITS_PER_IN;
const FONT: &str = "Arial, Helvetica, sans-serif";
const INK: &str = "#222222";
const INK2: &str = "#555555";
const GRID: &str = "#e6e6e6";
/// The 1% FDR the files are written at
const CUTOFF: f32 = 0.01;
/// The FDRs of the curves: 0 to 10% in steps of 0.1%
const STEPS: usize = 100;
const MAX_FDR: f64 = 0.10;
const BINS: usize = 60;

/// A kind of crosslink, as the reports' `Crosslink type` and the FDR groups
/// have them
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Inter,
    Intra,
    Homomeric,
    Loop,
    Multivalent,
}

impl Kind {
    const ALL: [Kind; 5] = [Kind::Inter, Kind::Intra, Kind::Homomeric, Kind::Loop, Kind::Multivalent];

    pub fn label(self) -> &'static str {
        match self {
            Kind::Inter => "inter-protein",
            Kind::Intra => "intra-protein",
            Kind::Homomeric => "homomeric",
            Kind::Loop => "loop-links",
            Kind::Multivalent => "multivalent",
        }
    }

    /// The mobiligram's and the crosslink plot's colours; homomeric pairs
    /// (one peptide twice) Okabe-Ito blue
    fn color(self) -> String {
        let class = match self {
            Kind::Inter => Class::InterProtein,
            Kind::Intra => Class::IntraProtein,
            Kind::Loop => Class::Loop,
            Kind::Multivalent => Class::Multivalent,
            Kind::Homomeric => return "#0072b2".into(),
        };
        let c = class.color();
        format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b())
    }
}

/// Target-target, target-decoy, decoy-decoy
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pair {
    TT,
    TD,
    DD,
}

impl Pair {
    const ALL: [Pair; 3] = [Pair::TT, Pair::TD, Pair::DD];

    fn label(self) -> &'static str {
        match self {
            Pair::TT => "targets",
            Pair::TD => "target-decoy",
            Pair::DD => "decoy-decoy",
        }
    }

    /// XNova's fuchsia, orange and grey (validated for colour-vision
    /// deficiency with the README's figures)
    fn color(self) -> &'static str {
        match self {
            Pair::TT => "#d6006f",
            Pair::TD => "#e59400",
            Pair::DD => "#8c8781",
        }
    }
}

/// A rank-1 match of `crosslinks.sage.tsv`, as the figures need it
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub kind: Kind,
    /// A precursor of guessed charge: an FDR group of its own
    pub guessed: bool,
    pub pair: Pair,
    /// What the FDR ranks it by (see [`rank_score`])
    pub score: f64,
    pub spectrum_q: f32,
    pub crosslink_q: f32,
    /// The unique crosslink it is a match of: its peptides and link sites,
    /// either way round, or its species
    pub key: String,
    /// The proteins of one of its peptides are all entrapment ones
    pub entrapment: bool,
}

/// What the FDR ranks a match by, as sage-core's `crosslink::rank_score`:
/// a pair's weaker peptide score plus its partner's evidence, a loop-link's
/// or species' hyperscore; then the diagnostic ions' bonus
pub fn rank_score(pair: bool, score_a: f64, score_b: f64, hyperscore: f64, partner_bonus: f64, diagnostic_bonus: f64) -> f64 {
    (if pair { score_a.min(score_b) + partner_bonus } else { hyperscore }) + diagnostic_bonus
}

/// The rank-1 matches of a results folder's `crosslinks.sage.tsv`; `tag`:
/// the entrapment proteins' tag, if the search had them
pub fn read(folder: &Path, tag: Option<&str>) -> Result<Vec<Row>, String> {
    let path = folder.join("crosslinks.sage.tsv");
    let text = std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default();
    let col: HashMap<&str, usize> = header.split('\t').enumerate().map(|(i, h)| (h, i)).collect();
    for needed in ["rank", "class", "link_type", "spectrum_q", "crosslink_q", "hyperscore"] {
        if !col.contains_key(needed) {
            return Err(format!("{}: no `{needed}` column", path.display()));
        }
    }
    let mut rows = Vec::new();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let get = |name: &str| col.get(name).and_then(|&i| f.get(i)).copied().unwrap_or("");
        let num = |name: &str| get(name).parse::<f64>().unwrap_or(0.0);
        if get("rank").parse::<u32>().unwrap_or(1) > 1 {
            continue;
        }
        let pair = match get("class") {
            "TT" => Pair::TT,
            "TD" => Pair::TD,
            "DD" => Pair::DD,
            _ => continue,
        };
        let link_type = get("link_type");
        let kind = match link_type {
            "loop" => Kind::Loop,
            "multivalent" => Kind::Multivalent,
            _ if get("overlap") == "identical" => Kind::Homomeric,
            _ if get("intra_protein") == "true" => Kind::Intra,
            _ => Kind::Inter,
        };
        let key = match kind {
            Kind::Loop => format!("{}|{}-{}", get("peptide_a"), get("link_a"), get("link_b")),
            Kind::Multivalent => get("species").to_string(),
            _ => {
                let (a, b) = (format!("{}|{}", get("peptide_a"), get("link_a")), format!("{}|{}", get("peptide_b"), get("link_b")));
                if a <= b { format!("{a}+{b}") } else { format!("{b}+{a}") }
            }
        };
        let entrapment = tag.is_some_and(|tag| {
            [get("proteins_a"), get("proteins_b")]
                .iter()
                .filter(|l| !l.is_empty())
                .any(|l| l.split(';').all(|p| p.contains(tag)))
        });
        rows.push(Row {
            kind,
            guessed: get("charge_guessed") == "true",
            pair,
            score: rank_score(
                link_type == "crosslink",
                num("score_a"),
                num("score_b"),
                num("hyperscore"),
                num("partner_bonus"),
                num("diagnostic_bonus"),
            ),
            spectrum_q: get("spectrum_q").parse().unwrap_or(1.0),
            crosslink_q: get("crosslink_q").parse().unwrap_or(1.0),
            key,
            entrapment,
        });
    }
    Ok(rows)
}

// ---------------------------------------------------------------- the numbers

/// An FDR group's histograms of the FDR score
#[derive(Clone, Debug, PartialEq)]
pub struct Histogram {
    pub kind: Kind,
    pub guessed: bool,
    /// Lower edge of the first bin, and the bins' width
    pub from: f64,
    pub width: f64,
    /// Matches per bin, by [`Pair::ALL`]
    pub counts: [Vec<usize>; 3],
    /// Matches in all, by [`Pair::ALL`]
    pub totals: [usize; 3],
    /// Targets at 1% CSM FDR, and the lowest FDR score among them
    pub accepted: usize,
    pub threshold: Option<f64>,
}

impl Histogram {
    fn name(&self) -> String {
        if self.guessed {
            format!("{}, guessed charge", self.kind.label())
        } else {
            self.kind.label().to_string()
        }
    }
}

/// The histograms of every FDR group with matches, in [`Kind::ALL`]'s order
/// (recorded charges first)
pub fn histograms(rows: &[Row]) -> Vec<Histogram> {
    let mut groups: BTreeMap<(bool, Kind), Vec<&Row>> = BTreeMap::new();
    for r in rows {
        groups.entry((r.guessed, r.kind)).or_default().push(r);
    }
    groups
        .into_iter()
        .map(|((guessed, kind), rows)| {
            let lo = rows.iter().map(|r| r.score).fold(f64::MAX, f64::min);
            let hi = rows.iter().map(|r| r.score).fold(f64::MIN, f64::max);
            let width = ((hi - lo) / BINS as f64).max(1e-6);
            let mut counts = [vec![0; BINS], vec![0; BINS], vec![0; BINS]];
            let mut totals = [0; 3];
            for r in &rows {
                let i = Pair::ALL.iter().position(|p| *p == r.pair).unwrap_or(0);
                counts[i][(((r.score - lo) / width) as usize).min(BINS - 1)] += 1;
                totals[i] += 1;
            }
            let accepted: Vec<f64> = rows.iter().filter(|r| r.pair == Pair::TT && r.spectrum_q <= CUTOFF).map(|r| r.score).collect();
            Histogram {
                kind,
                guessed,
                from: lo,
                width,
                counts,
                totals,
                accepted: accepted.len(),
                threshold: accepted.into_iter().reduce(f64::min),
            }
        })
        .collect()
}

/// The unique target crosslinks of each kind accepted at each FDR of
/// [`fdr_steps`]: a crosslink is accepted at `t` when one of its matches has
/// both its CSM q-value and its crosslink q-value at or below `t`
pub fn crosslinks_by_fdr(rows: &[Row]) -> BTreeMap<Kind, Vec<usize>> {
    let mut best: HashMap<(&str, Kind), f32> = HashMap::new();
    for r in rows.iter().filter(|r| r.pair == Pair::TT) {
        let q = r.spectrum_q.max(r.crosslink_q);
        let e = best.entry((r.key.as_str(), r.kind)).or_insert(f32::MAX);
        *e = e.min(q);
    }
    let mut out = BTreeMap::new();
    for kind in Kind::ALL {
        let qs: Vec<f32> = best.iter().filter(|((_, k), _)| *k == kind).map(|(_, q)| *q).collect();
        if qs.is_empty() {
            continue;
        }
        out.insert(kind, fdr_steps().iter().map(|&t| qs.iter().filter(|&&q| q <= t).count()).collect());
    }
    out
}

/// 0 to 10% in steps of 0.1%
fn fdr_steps() -> Vec<f32> {
    (0..=STEPS).map(|i| (i as f64 * MAX_FDR / STEPS as f64) as f32 + 1e-7).collect()
}

/// At each FDR of [`fdr_steps`], the target CSMs (CSM q-value) of the
/// original and of the entrapment proteins, and the false share they give
/// (`ratio`: of the entrapment to the original database, for pairs)
pub fn entrapment_by_fdr(rows: &[Row], ratio: f64) -> Vec<sage_core::entrapment::EntrapmentEstimate> {
    fdr_steps()
        .into_iter()
        .map(|t| {
            let accepted = rows.iter().filter(|r| r.pair == Pair::TT && r.spectrum_q <= t);
            let (mut targets, mut entrapments) = (0, 0);
            for r in accepted {
                if r.entrapment {
                    entrapments += 1;
                } else {
                    targets += 1;
                }
            }
            sage_core::entrapment::estimate("crosslink-spectrum matches", t, targets, entrapments, ratio)
        })
        .collect()
}

// ---------------------------------------------------------------- drawing

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// A figure `height` units tall around `body`, white behind
fn document(height: f64, body: &str) -> String {
    format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH_IN}in" height="{:.3}in" viewBox="0 0 {W} {height:.1}"><rect width="100%" height="100%" fill="white"/><g font-family="{FONT}">{body}</g></svg>
"#,
        height / UNITS_PER_IN
    )
}

fn text(out: &mut String, x: f64, y: f64, s: &str, size: f64, color: &str, anchor: &str, bold: bool) {
    let weight = if bold { r#" font-weight="bold""# } else { "" };
    let _ = write!(out, r#"<text x="{x:.1}" y="{y:.1}" font-size="{size}" fill="{color}" text-anchor="{anchor}"{weight}>{}</text>"#, esc(s));
}

fn line(out: &mut String, (x1, y1): (f64, f64), (x2, y2): (f64, f64), color: &str, width: f64, dashed: bool) {
    let dash = if dashed { r#" stroke-dasharray="6 5""# } else { "" };
    let _ = write!(out, r#"<line x1="{x1:.1}" y1="{y1:.1}" x2="{x2:.1}" y2="{y2:.1}" stroke="{color}" stroke-width="{width}"{dash}/>"#);
}

fn polyline(out: &mut String, points: &[(f64, f64)], color: &str, width: f64, dashed: bool) {
    let dash = if dashed { r#" stroke-dasharray="6 5""# } else { "" };
    let pts: Vec<String> = points.iter().map(|(x, y)| format!("{x:.1},{y:.1}")).collect();
    let _ = write!(
        out,
        r#"<polyline points="{}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{dash}/>"#,
        pts.join(" ")
    );
}

/// A row of swatches and labels from `x`; returns where it ends
fn legend(out: &mut String, mut x: f64, y: f64, entries: &[(String, String, bool)]) -> f64 {
    for (color, label, dashed) in entries {
        line(out, (x, y - 4.0), (x + 22.0, y - 4.0), color, 3.0, *dashed);
        text(out, x + 28.0, y, label, 13.0, INK, "start", false);
        x += 28.0 + label.chars().count() as f64 * 6.6 + 22.0;
    }
    x
}

/// Thousands with commas: 12,345
fn thousands(n: usize) -> String {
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

/// A tick label for a score: no decimals unless the step needs them
fn tick_text(v: f64, step: f64) -> String {
    if step >= 1.0 {
        format!("{v:.0}")
    } else {
        format!("{v:.1}")
    }
}

/// The score histograms, a panel per FDR group, two side by side
pub fn scores_svg(groups: &[Histogram], title: &str) -> String {
    let (left, gap_x, pw, ph, head, foot) = (70.0, 66.0, 445.0, 210.0, 52.0, 52.0);
    let top = 104.0;
    let rows = groups.len().div_ceil(2).max(1);
    let height = top + rows as f64 * (head + ph + foot) + 10.0;
    let mut b = String::new();
    text(&mut b, 20.0, 30.0, title, 17.0, INK, "start", true);
    text(
        &mut b,
        20.0,
        52.0,
        "Rank-1 matches by the score the FDR ranks them by, in each FDR group (counts on a log scale)",
        13.0,
        INK2,
        "start",
        false,
    );
    let mut entries: Vec<(String, String, bool)> = Pair::ALL.iter().map(|p| (p.color().to_string(), p.label().to_string(), false)).collect();
    entries.push((INK.to_string(), "lowest target at 1% CSM FDR".to_string(), true));
    legend(&mut b, 20.0, 80.0, &entries);
    for (i, g) in groups.iter().enumerate() {
        let px = left + (i % 2) as f64 * (pw + gap_x);
        let py = top + (i / 2) as f64 * (head + ph + foot) + head;
        let hi = g.from + g.width * BINS as f64;
        let xs = |s: f64| px + (s - g.from) / (hi - g.from) * pw;
        let most = g.counts.iter().flat_map(|c| c.iter()).copied().max().unwrap_or(1).max(1);
        let decades = (((most + 1) as f64).log10().ceil() as i32).max(1);
        let ys = |n: usize| py + ph - ((n + 1) as f64).log10() / decades as f64 * ph;
        // heading: the group and its targets at 1%; the matches in all
        let targets = if g.accepted == 1 { "target" } else { "targets" };
        text(&mut b, px, py - 30.0, &format!("{}: {} {targets} at 1% CSM FDR", g.name(), thousands(g.accepted)), 14.0, INK, "start", true);
        let all: Vec<String> = Pair::ALL.iter().zip(g.totals).map(|(p, n)| format!("{} {}", thousands(n), p.label())).collect();
        text(&mut b, px, py - 12.0, &all.join(", "), 12.0, INK2, "start", false);
        // the count axis: 0, 10, 100, ... (log(n + 1))
        for d in 0..=decades {
            let y = ys(if d == 0 { 0 } else { 10usize.pow(d as u32) - 1 });
            line(&mut b, (px, y), (px + pw, y), GRID, 1.0, false);
            let label = if d == 0 { "0".to_string() } else { thousands(10usize.pow(d as u32)) };
            text(&mut b, px - 7.0, y + 4.0, &label, 11.0, INK2, "end", false);
        }
        // the score axis
        let step = figure::tick_step(hi - g.from, 5.0);
        let mut t = (g.from / step).ceil() * step;
        while t <= hi + 1e-9 {
            let x = xs(t);
            line(&mut b, (x, py + ph), (x, py + ph + 5.0), INK2, 1.0, false);
            text(&mut b, x, py + ph + 19.0, &tick_text(t, step), 11.0, INK2, "middle", false);
            t += step;
        }
        line(&mut b, (px, py + ph), (px + pw, py + ph), INK2, 1.0, false);
        text(&mut b, px + pw / 2.0, py + ph + 38.0, "FDR score", 12.0, INK2, "middle", false);
        // the histograms as steps, decoy-decoy first, targets on top
        for (p, counts) in Pair::ALL.iter().zip(&g.counts).rev() {
            if counts.iter().all(|&n| n == 0) {
                continue;
            }
            let mut points = vec![(px, py + ph)];
            for (k, &n) in counts.iter().enumerate() {
                let (x0, x1) = (xs(g.from + k as f64 * g.width), xs(g.from + (k + 1) as f64 * g.width));
                points.push((x0, ys(n)));
                points.push((x1, ys(n)));
            }
            points.push((px + pw, py + ph));
            polyline(&mut b, &points, p.color(), 2.4, false);
        }
        if let Some(s) = g.threshold {
            let x = xs(s);
            line(&mut b, (x, py), (x, py + ph), INK, 1.6, true);
        }
    }
    document(height, &b)
}

/// Curves against the FDR (0-10%) with labels at their ends; `y_label`, and
/// the dashed line at 1%
fn curves_svg(title: &str, subtitle: &str, y_label: &str, curves: &[(String, String, Vec<f64>, bool)], y_max: f64, percent: bool, diagonal: bool) -> String {
    let (x0, x1, top, bottom) = (90.0, 760.0, 96.0, 470.0);
    let height = bottom + 70.0;
    let px = |t: f64| x0 + t / MAX_FDR * (x1 - x0);
    let (top_value, step) = if percent {
        let step = figure::tick_step(y_max, 5.0);
        (((y_max / step).ceil() * step).max(step), step)
    } else {
        let step = figure::tick_step(y_max.max(1.0), 5.0).max(1.0);
        (((y_max / step).ceil() * step).max(step), step)
    };
    let py = |v: f64| bottom - v / top_value * (bottom - top);
    let mut b = String::new();
    text(&mut b, 20.0, 30.0, title, 17.0, INK, "start", true);
    text(&mut b, 20.0, 52.0, subtitle, 13.0, INK2, "start", false);
    // grid and axes
    let mut v = 0.0;
    while v <= top_value + 1e-9 {
        let y = py(v);
        line(&mut b, (x0, y), (x1, y), GRID, 1.0, false);
        let label = if percent { format!("{}%", trim(v * 100.0)) } else { thousands(v.round() as usize) };
        text(&mut b, x0 - 8.0, y + 4.0, &label, 11.0, INK2, "end", false);
        v += step;
    }
    for k in 0..=5 {
        let t = MAX_FDR * k as f64 / 5.0;
        let x = px(t);
        line(&mut b, (x, bottom), (x, bottom + 5.0), INK2, 1.0, false);
        text(&mut b, x, bottom + 19.0, &format!("{}%", trim(t * 100.0)), 11.0, INK2, "middle", false);
    }
    line(&mut b, (x0, bottom), (x1, bottom), INK2, 1.0, false);
    text(&mut b, (x0 + x1) / 2.0, bottom + 40.0, "reported FDR (q-value at or below)", 12.0, INK2, "middle", false);
    let _ = write!(
        b,
        r#"<text transform="translate(24,{:.1}) rotate(-90)" font-size="12" fill="{INK2}" text-anchor="middle">{}</text>"#,
        (top + bottom) / 2.0,
        esc(y_label)
    );
    if diagonal {
        let end = MAX_FDR.min(top_value);
        line(&mut b, (px(0.0), py(0.0)), (px(end), py(end)), "#bbbbbb", 1.5, true);
        text(&mut b, px(end) - 4.0, py(end) - 6.0, "estimated = reported", 11.0, INK2, "end", false);
    }
    // 1%: where the files are
    line(&mut b, (px(CUTOFF as f64), top), (px(CUTOFF as f64), bottom), INK, 1.6, true);
    text(&mut b, px(CUTOFF as f64) + 5.0, top + 12.0, "1%: the files", 11.0, INK, "start", false);
    // the curves, labelled at their ends, at least 15 units apart
    let mut labels = Vec::new();
    for (color, label, values, dashed) in curves {
        let points: Vec<(f64, f64)> = values.iter().enumerate().map(|(i, &v)| (px(MAX_FDR * i as f64 / STEPS as f64), py(v))).collect();
        polyline(&mut b, &points, color, 2.6, *dashed);
        if let Some(&(_, y)) = points.last() {
            labels.push((y + 4.0, label.clone(), color.clone()));
        }
    }
    labels.sort_by(|a, b| a.0.total_cmp(&b.0));
    for i in 1..labels.len() {
        labels[i].0 = labels[i].0.max(labels[i - 1].0 + 15.0);
    }
    // above the axis's numbers: the lowest no lower than the axis, the others stacked up from it
    let floor = bottom - 4.0;
    if labels.last().is_some_and(|l| l.0 > floor) {
        let n = labels.len();
        labels[n - 1].0 = floor;
        for i in (0..n - 1).rev() {
            labels[i].0 = labels[i].0.min(labels[i + 1].0 - 15.0);
        }
    }
    for (y, label, color) in labels {
        let _ = write!(b, r#"<rect x="{:.1}" y="{:.1}" width="9" height="9" rx="2" fill="{color}"/>"#, x1 + 8.0, y - 9.0);
        text(&mut b, x1 + 22.0, y, &label, 12.0, INK, "start", false);
    }
    document(height, &b)
}

/// A number without trailing zeros: 2, 2.5
fn trim(v: f64) -> String {
    let s = format!("{v:.2}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// The unique crosslinks accepted against the FDR, a line per kind
pub fn crosslinks_svg(curves: &BTreeMap<Kind, Vec<usize>>, title: &str) -> String {
    let y_max = curves.values().flat_map(|c| c.iter()).copied().max().unwrap_or(0) as f64;
    let lines: Vec<(String, String, Vec<f64>, bool)> = curves
        .iter()
        .map(|(kind, values)| {
            let at_1 = values.get(STEPS / 10).copied().unwrap_or(0);
            (kind.color(), format!("{} ({} at 1%)", kind.label(), thousands(at_1)), values.iter().map(|&v| v as f64).collect(), false)
        })
        .collect();
    curves_svg(
        title,
        "Unique target crosslinks accepted (CSM and crosslink q-value) as the FDR goes from 0 to 10%, by kind",
        "unique crosslinks",
        &lines,
        y_max,
        false,
        false,
    )
}

/// The entrapment proteins' estimate of the false share against the
/// reported CSM FDR
pub fn entrapment_svg(estimates: &[sage_core::entrapment::EntrapmentEstimate], title: &str) -> String {
    let combined: Vec<f64> = estimates.iter().map(|e| if e.combined.is_finite() { e.combined } else { 0.0 }).collect();
    let lower: Vec<f64> = estimates.iter().map(|e| e.lower_bound).collect();
    let y_max = combined.iter().chain(&lower).copied().fold(MAX_FDR, f64::max);
    let at_1 = |v: &[f64]| v.get(STEPS / 10).copied().unwrap_or(0.0) * 100.0;
    let lines = vec![
        ("#d6006f".to_string(), format!("estimated false ({:.2}% at 1%)", at_1(&combined)), combined.clone(), false),
        ("#8c8781".to_string(), format!("at least false ({:.2}% at 1%)", at_1(&lower)), lower.clone(), false),
    ];
    curves_svg(
        title,
        "Entrapment: the false share of the target CSMs (CSM q-value) the entrapment proteins estimate",
        "false share of the CSMs",
        &lines,
        y_max,
        true,
        true,
    )
}

// ---------------------------------------------------------------- files

/// The search's entrapment tag and its crosslink database ratio, from
/// `results.json` (both, or no entrapment figure)
fn entrapment_of(folder: &Path) -> Option<(String, f64)> {
    let json: Value = serde_json::from_str(&std::fs::read_to_string(folder.join("results.json")).ok()?).ok()?;
    let tag = json.get("entrapment")?.get("tag")?.as_str()?.to_string();
    let ratio = json
        .get("qc")?
        .get("entrapment")?
        .as_array()?
        .iter()
        .find(|e| e.get("level").and_then(Value::as_str) == Some("crosslink-spectrum matches"))?
        .get("ratio")?
        .as_f64()?;
    (!tag.is_empty() && ratio > 0.0).then_some((tag, ratio))
}

/// One figure as SVG, PDF and PNG (300 dpi), and its numbers
fn write_one(dir: &Path, name: &str, svg: &str, table: &str) -> Result<Vec<PathBuf>, String> {
    let mut written = Vec::new();
    for format in [figure::Format::Svg, figure::Format::Pdf, figure::Format::Png] {
        let path = dir.join(format!("{name}.{}", format.extension()));
        figure::export(svg, format, 300, true, &path)?;
        written.push(path);
    }
    let path = dir.join(format!("{name}.tsv"));
    std::fs::write(&path, table).map_err(|e| format!("{}: {e}", path.display()))?;
    written.push(path);
    Ok(written)
}

/// Write a crosslink search's target-decoy figures into the results
/// folder's [`FOLDER`]. A folder without crosslink matches gets none.
/// Returns the files written and a line for the log.
pub fn write_figures(folder: &Path) -> Result<(Vec<PathBuf>, Option<String>), String> {
    if !folder.join("crosslinks.sage.tsv").exists() {
        return Ok((Vec::new(), None));
    }
    let entrapment = entrapment_of(folder);
    let rows = read(folder, entrapment.as_ref().map(|(tag, _)| tag.as_str()))?;
    if rows.is_empty() {
        return Ok((Vec::new(), None));
    }
    let name = folder.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let dir = folder.join(FOLDER);
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut written = Vec::new();

    let groups = histograms(&rows);
    let mut table = String::from("group\tfrom\tto\ttargets\ttarget_decoy\tdecoy_decoy\n");
    for g in &groups {
        for k in 0..BINS {
            let (from, to) = (g.from + k as f64 * g.width, g.from + (k + 1) as f64 * g.width);
            let _ = writeln!(table, "{}\t{from:.3}\t{to:.3}\t{}\t{}\t{}", g.name(), g.counts[0][k], g.counts[1][k], g.counts[2][k]);
        }
    }
    written.extend(write_one(&dir, "fdr_scores", &scores_svg(&groups, &format!("{name}: FDR scores of the rank-1 matches")), &table)?);

    let curves = crosslinks_by_fdr(&rows);
    let mut table = String::from("fdr");
    for kind in curves.keys() {
        let _ = write!(table, "\t{}", kind.label());
    }
    table.push('\n');
    for (i, t) in fdr_steps().iter().enumerate() {
        let _ = write!(table, "{:.3}", t);
        for values in curves.values() {
            let _ = write!(table, "\t{}", values[i]);
        }
        table.push('\n');
    }
    written.extend(write_one(&dir, "fdr_crosslinks", &crosslinks_svg(&curves, &format!("{name}: unique crosslinks against the FDR")), &table)?);

    let mut note = format!(
        "FDR figures ({FOLDER}\\): FDR scores of {} FDR group{}, unique crosslinks against the FDR",
        groups.len(),
        if groups.len() == 1 { "" } else { "s" }
    );
    if let Some((_, ratio)) = entrapment {
        let estimates = entrapment_by_fdr(&rows, ratio);
        let mut table = String::from("fdr\ttargets\tentrapments\tratio\tat_least_false\testimated_false\n");
        for e in &estimates {
            let _ = writeln!(table, "{:.3}\t{}\t{}\t{:.3}\t{:.5}\t{:.5}", e.fdr, e.targets, e.entrapments, e.ratio, e.lower_bound, e.combined);
        }
        written.extend(write_one(&dir, "fdr_entrapment", &entrapment_svg(&estimates, &format!("{name}: entrapment against the reported FDR")), &table)?);
        note.push_str(", entrapment against the reported FDR");
    }
    Ok((written, Some(note)))
}

#[cfg(test)]
mod test {
    use super::*;

    /// The score of each match is the one sage-core's FDR ranks it by
    #[test]
    fn scores_as_the_fdr_ranks() {
        use sage_core::crosslink::{rank_score as core, CrosslinkMatch, LinkKind};
        use sage_core::database::PeptideIx;
        let pair = CrosslinkMatch {
            kind: LinkKind::Inter,
            beta: Some(PeptideIx(1)),
            alpha_score: 31.5,
            beta_score: 18.25,
            hyperscore: 49.0,
            partner_bonus: 7.5,
            diagnostic_bonus: 2.0,
            ..Default::default()
        };
        assert_eq!(rank_score(true, 31.5, 18.25, 49.0, 7.5, 2.0), core(&pair));
        let looped = CrosslinkMatch { kind: LinkKind::Loop, beta: None, partner_bonus: 0.0, ..pair.clone() };
        assert_eq!(rank_score(false, 31.5, 18.25, 49.0, 0.0, 2.0), core(&looped));
    }

    fn folder(name: &str, rows: &[&str], json: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("xnova-fdr-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let header = "rank\tclass\tlink_type\tpeptide_a\tpeptide_b\tlink_a\tlink_b\tproteins_a\tproteins_b\tintra_protein\thyperscore\tscore_a\tscore_b\tspectrum_q\tcrosslink_q\tspecies\toverlap\tdiagnostic_bonus\tpartner_bonus\tcharge_guessed";
        std::fs::write(dir.join("crosslinks.sage.tsv"), format!("{header}\n{}\n", rows.join("\n"))).unwrap();
        std::fs::write(dir.join("results.json"), json).unwrap();
        dir
    }

    /// Groups, scores, thresholds and the curve against the FDR from a TSV
    #[test]
    fn reads_groups_scores_and_curves() {
        let rows = [
            // an inter-protein crosslink twice (scores 20 and 12: the weaker peptide), at 0.1% and 2%
            "1\tTT\tcrosslink\tAAK\tCCK\t3\t3\tsp|P1|A\tsp|P2|B\tfalse\t40\t20\t25\t0.001\t0.001\t\t\t0\t0\tfalse",
            "1\tTT\tcrosslink\tCCK\tAAK\t3\t3\tsp|P2|B\tsp|P1|A\tfalse\t30\t12\t30\t0.02\t0.001\t\t\t0\t0\tfalse",
            // a decoy of each kind, a rank 2 match (left out), an intra-protein pair, a loop-link
            "1\tTD\tcrosslink\tAAK\tKCC\t3\t1\tsp|P1|A\trev_sp|P2|B\tfalse\t20\t8\t9\t0.5\t0.5\t\t\t0\t0\tfalse",
            "1\tDD\tcrosslink\tKAA\tKCC\t1\t1\trev_sp|P1|A\trev_sp|P2|B\tfalse\t15\t7\t8\t0.6\t0.6\t\t\t0\t0\tfalse",
            "2\tTT\tcrosslink\tAAK\tCCK\t3\t3\tsp|P1|A\tsp|P2|B\tfalse\t35\t18\t17\t1\t1\t\t\t0\t0\tfalse",
            "1\tTT\tcrosslink\tAAK\tDDK\t3\t3\tsp|P1|A\tsp|P1|A\ttrue\t50\t22\t28\t0.001\t0.003\t\t\t1.5\t0\tfalse",
            "1\tTT\tloop\tEEKKR\t\t3\t4\tsp|P3|C\t\ttrue\t44\t44\t0\t0.004\t0.02\t\t\t0\t0\tfalse",
            // one peptide twice; a match of a guessed charge; an entrapment pair
            "1\tTT\tcrosslink\tGGK\tGGK\t3\t3\tsp|P1|A\tsp|P1|A\ttrue\t30\t15\t15\t0.001\t0.001\t\tidentical\t0\t0\tfalse",
            "1\tTT\tcrosslink\tAAK\tHHK\t3\t3\tsp|P1|A\tsp|P4|D\tfalse\t33\t16\t17\t0.001\t0.001\t\t\t0\t0\ttrue",
            "1\tTT\tcrosslink\tAAK\tMMK\t3\t3\tsp|P1|A\tENTRAP_sp|P5|E\tfalse\t33\t16\t17\t0.005\t0.005\t\t\t0\t0\tfalse",
        ];
        let json = r#"{"entrapment": {"tag": "ENTRAP_"}, "qc": {"entrapment": [{"level": "crosslink-spectrum matches", "ratio": 1.0}]}}"#;
        let dir = folder("read", &rows, json);
        let (tag, ratio) = entrapment_of(&dir).unwrap();
        assert_eq!((tag.as_str(), ratio), ("ENTRAP_", 1.0));
        let read = read(&dir, Some(&tag)).unwrap();
        assert_eq!(read.len(), 9, "the rank 2 match left out");
        assert_eq!(read[0].key, read[1].key, "either way round, one crosslink");
        assert_eq!((read[1].score, read[4].score, read[5].score), (12.0, 23.5, 44.0), "the weaker peptide, plus the bonus; a loop-link's hyperscore");
        assert_eq!((read[6].kind, read[7].kind, read[7].guessed), (Kind::Homomeric, Kind::Inter, true));
        assert!(read[8].entrapment && !read[7].entrapment);

        let groups = histograms(&read);
        let names: Vec<String> = groups.iter().map(Histogram::name).collect();
        assert_eq!(names, ["inter-protein", "intra-protein", "homomeric", "loop-links", "inter-protein, guessed charge"]);
        // inter-protein: 3 targets (one at 2%), a target-decoy, a decoy-decoy; the lowest target at 1% scores 16
        let inter = &groups[0];
        assert_eq!((inter.totals, inter.accepted, inter.threshold), ([3, 1, 1], 2, Some(16.0)));
        assert_eq!(inter.counts[0].iter().sum::<usize>(), 3);

        // the crosslinks against the FDR: at 1%, the inter-protein ones (the entrapment pair too), and the intra-protein one
        let curves = crosslinks_by_fdr(&read);
        assert_eq!(curves[&Kind::Inter][10], 3, "AAK-CCK, AAK-HHK (guessed charge), AAK-MMK");
        assert_eq!((curves[&Kind::Intra][10], curves[&Kind::Loop][10], curves[&Kind::Loop][20]), (1, 0, 1), "the loop-link at 2%");
        assert_eq!((curves[&Kind::Homomeric][0], curves[&Kind::Homomeric][1]), (0, 1), "q 0.001: from 0.1%");

        // entrapment: at 1%, 6 target CSMs, one of them of an entrapment protein
        let e = entrapment_by_fdr(&read, ratio);
        assert_eq!((e[10].targets, e[10].entrapments), (5, 1));
        assert!((e[10].combined - 2.0 / 6.0).abs() < 1e-9);

        // the figures and tables
        let (written, note) = write_figures(&dir).unwrap();
        let names: Vec<String> = written.iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect();
        for needed in ["fdr_scores.svg", "fdr_scores.pdf", "fdr_scores.png", "fdr_scores.tsv", "fdr_crosslinks.png", "fdr_entrapment.svg", "fdr_entrapment.tsv"] {
            assert!(names.iter().any(|n| n == needed), "{needed}: {names:?}");
        }
        assert!(note.unwrap().contains("FDR scores of 5 FDR groups"));
        let scores = std::fs::read_to_string(dir.join(FOLDER).join("fdr_scores.svg")).unwrap();
        assert!(scores.contains("inter-protein: 2 targets at 1% CSM FDR") && scores.contains("stroke-dasharray"));
        assert!(scores.contains("inter-protein, guessed charge: 1 target at 1% CSM FDR"), "one target");
        let table = std::fs::read_to_string(dir.join(FOLDER).join("fdr_crosslinks.tsv")).unwrap();
        assert!(table.starts_with("fdr\tinter-protein\tintra-protein\thomomeric\tloop-links\n"), "{table}");
        assert_eq!(table.lines().count(), STEPS + 2);
        let _ = std::fs::remove_dir_all(&dir);

        // no entrapment proteins: no entrapment figure
        let dir = folder("plain", &rows[..2], "{}");
        let (written, _) = write_figures(&dir).unwrap();
        assert!(written.iter().all(|p| !p.to_string_lossy().contains("entrapment")));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
