//! The acquisition methods Thermo `.raw` files carry in their header: the
//! LC method (a Chromeleon / Dionex script: gradient, flow, column oven, run
//! time) and the MS method (Xcalibur's summary: resolutions, AGC targets,
//! injection times, isolation windows, collision energies, dynamic
//! exclusion). The text is read once per method name; the page shows it and
//! the settings read from it. Other formats give the method's name only.

use super::runs::RunMeta;
use serde::Serialize;
use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

#[derive(Serialize, Clone, Debug, Default)]
pub struct Method {
    pub name: String,
    /// Indices into the runs
    pub runs: Vec<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub instrument: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lc: Option<Lc>,
    /// `[section, setting, value]`, e.g. `["MS1", "Resolution", "120,000"]`
    pub ms: Vec<[String; 3]>,
    /// The method's text: LC, then MS
    #[serde(skip_serializing_if = "String::is_empty")]
    pub text: String,
}

#[derive(Serialize, Clone, Debug, Default, PartialEq)]
pub struct Lc {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub system: Option<String>,
    /// min
    #[serde(skip_serializing_if = "Option::is_none")]
    pub run_time: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flow: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub oven: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pump: Option<String>,
    /// `[min, %B]`
    pub gradient: Vec<[f64; 2]>,
}

/// Each method name's runs, and its text and settings from its first run
pub fn collect(paths: &[Option<PathBuf>], metas: &[RunMeta]) -> Vec<Method> {
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for (i, m) in metas.iter().enumerate() {
        let name = m.method_name.clone().unwrap_or_default();
        let thermo = paths[i].as_ref().map_or(false, |p| p.to_string_lossy().to_ascii_lowercase().ends_with(".raw"));
        if name.is_empty() && !thermo {
            continue;
        }
        match groups.iter_mut().find(|g| g.0 == name) {
            Some(g) => g.1.push(i),
            None => groups.push((name, vec![i])),
        }
    }
    groups
        .into_iter()
        .enumerate()
        .map(|(n, (name, runs))| {
            let first = runs[0];
            let mut method = paths[first]
                .as_deref()
                .filter(|p| p.to_string_lossy().to_ascii_lowercase().ends_with(".raw"))
                .and_then(|p| thermo_text(p))
                .map(|blocks| from_blocks(&blocks, metas[first].rt_end))
                .unwrap_or_default();
            method.name = if name.is_empty() { format!("Method {}", n + 1) } else { name };
            method.runs = runs;
            method
        })
        .filter(|m| !m.runs.is_empty())
        .collect()
}

/// The text blocks of a Thermo file's header (before its scan data)
fn thermo_text(path: &Path) -> Option<Vec<String>> {
    let raw = sage_plus_raw::RawFileReader::open_path(path).ok()?;
    let limit = raw.data_addr.min(48 << 20);
    let mut bytes = Vec::new();
    std::fs::File::open(path).ok()?.take(limit).read_to_end(&mut bytes).ok()?;
    Some(utf16_blocks(&bytes, 80))
}

/// Runs of readable UTF-16LE text at least `min_chars` long, mostly ASCII,
/// in file order, each once
pub(crate) fn utf16_blocks(bytes: &[u8], min_chars: usize) -> Vec<String> {
    let readable = |u: u16| matches!(u, 9 | 10 | 13 | 0x20..=0x7E | 0xA0..=0x24FF) && !(0xD800..0xE000).contains(&u);
    let mut found: Vec<(usize, String)> = Vec::new();
    for align in 0..2usize {
        let mut start = align;
        let mut run: Vec<u16> = Vec::new();
        let mut i = align;
        while i + 1 < bytes.len() {
            let u = u16::from_le_bytes([bytes[i], bytes[i + 1]]);
            if readable(u) {
                if run.is_empty() {
                    start = i;
                }
                run.push(u);
            } else {
                if run.len() >= min_chars {
                    found.push((start, String::from_utf16_lossy(&run)));
                }
                run.clear();
            }
            i += 2;
        }
        if run.len() >= min_chars {
            found.push((start, String::from_utf16_lossy(&run)));
        }
    }
    found.sort_by_key(|f| f.0);
    let mut out: Vec<String> = Vec::new();
    for (_, text) in found {
        let ascii = text.chars().filter(char::is_ascii).count();
        if ascii * 100 < text.chars().count() * 85 {
            continue;
        }
        // a run can start or end with a few bytes that only look like text
        let text = text.trim_matches(|c: char| !c.is_ascii_graphic());
        let clean = readable_lines(text);
        if clean.len() >= min_chars && !out.contains(&clean) {
            out.push(clean);
        }
    }
    out
}

/// The text without XML lines and runs of blank lines
fn readable_lines(text: &str) -> String {
    let mut out = String::new();
    let mut blank = 0;
    for line in text.replace("\r\n", "\n").replace('\r', "\n").lines() {
        let trimmed = line.trim();
        if trimmed.starts_with('<') {
            continue;
        }
        if trimmed.is_empty() {
            blank += 1;
            if blank > 1 {
                continue;
            }
        } else {
            blank = 0;
        }
        out.push_str(line.trim_end());
        out.push('\n');
    }
    out.trim().to_string()
}

/// The method's LC and MS parts among the header's text blocks: the first
/// block with a gradient, and the MS block whose duration is nearest the
/// run's (a file can hold an older method too)
fn from_blocks(blocks: &[String], rt_end: Option<f64>) -> Method {
    let mut method = Method::default();
    let lc = blocks.iter().find_map(|b| parse_lc(b).map(|lc| (b, lc)));
    let ms: Vec<(&String, Option<String>, Vec<[String; 3]>)> = blocks
        .iter()
        .map(|b| {
            let (instrument, facts) = parse_ms(b);
            (b, instrument, facts)
        })
        .filter(|(_, _, facts)| facts.iter().filter(|f| f[0] != "Global").count() >= 2)
        .collect();
    let duration = |facts: &[[String; 3]]| {
        facts
            .iter()
            .find(|f| f[1] == "Method duration")
            .and_then(|f| f[2].split_whitespace().next().and_then(|v| v.parse::<f64>().ok()))
    };
    let best = ms.iter().min_by(|a, b| {
        let off = |facts: &[[String; 3]]| match (duration(facts), rt_end) {
            (Some(d), Some(end)) => (d - end).abs(),
            _ => f64::MAX / 2.0,
        };
        off(&a.2).total_cmp(&off(&b.2))
    });
    let mut text = String::new();
    if let Some((block, lc)) = lc {
        method.lc = Some(lc);
        text.push_str(&cap(block, 40_000));
    }
    if let Some((block, instrument, facts)) = best {
        method.instrument = instrument.clone();
        method.ms = facts.clone();
        if !text.is_empty() {
            text.push_str("\n\n");
        }
        text.push_str(&cap(block, 40_000));
    }
    method.text = text;
    method
}

fn cap(text: &str, limit: usize) -> String {
    if text.len() <= limit {
        return text.to_string();
    }
    let mut end = limit;
    while !text.is_char_boundary(end) {
        end -= 1;
    }
    format!("{}\n...", &text[..end])
}

/// The first number in `s` (`162.000 [min]` -> 162)
fn number(s: &str) -> Option<f64> {
    let s = s.trim_start();
    let end = s.find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-')).unwrap_or(s.len());
    s[..end].parse().ok()
}

/// A flow in µl/min, for choosing the analytical pump
fn flow_ul_min(value: f64, unit: &str) -> f64 {
    let unit = unit.to_ascii_lowercase();
    if unit.starts_with("nl") {
        value / 1000.0
    } else if unit.starts_with("ml") {
        value * 1000.0
    } else {
        value
    }
}

/// A Chromeleon / Dionex LC script: the analytical pump's %B over time
pub(crate) fn parse_lc(text: &str) -> Option<Lc> {
    if !text.contains("%B") || !text.contains("[min]") {
        return None;
    }
    let mut lc = Lc::default();
    let mut t = 0.0f64;
    let mut points: BTreeMap<String, Vec<[f64; 2]>> = BTreeMap::new();
    let mut flows: BTreeMap<String, (f64, String)> = BTreeMap::new();
    for line in text.lines() {
        let l = line.trim();
        if let Some(rest) = l.strip_prefix("Run time:") {
            lc.run_time = number(rest);
            continue;
        }
        if let Some(rest) = l.strip_prefix("Instrument:") {
            let system = rest.split(" on ").next().unwrap_or("").trim();
            if !system.is_empty() {
                lc.system = Some(system.to_string());
            }
            continue;
        }
        if l.starts_with("initial") {
            t = 0.0;
        }
        if let Some(pos) = l.find(" [min]") {
            if let Ok(time) = l[..pos].trim().parse::<f64>() {
                t = time;
            }
        }
        if let Some(i) = l.find(".%B.Value:") {
            let pump = l[..i].rsplit('.').next().unwrap_or("").to_string();
            if let Some(b) = number(&l[i + ".%B.Value:".len()..]) {
                points.entry(pump).or_default().push([t, b]);
            }
        } else if let Some(i) = l.find(".Flow.Nominal:") {
            let pump = l[..i].rsplit('.').next().unwrap_or("").to_string();
            let rest = &l[i + ".Flow.Nominal:".len()..];
            if let Some(v) = number(rest) {
                let unit = rest.split('[').nth(1).and_then(|u| u.split(']').next()).unwrap_or("").to_string();
                flows.entry(pump).or_insert((v, unit));
            }
        } else if l.starts_with("ColumnOven.Temperature.Nominal:") {
            let rest = &l["ColumnOven.Temperature.Nominal:".len()..];
            if let Some(v) = number(rest) {
                let unit = rest.split('[').nth(1).and_then(|u| u.split(']').next()).unwrap_or("°C");
                lc.oven = Some(format!("{v} {unit}"));
            }
        }
    }
    // the analytical pump: the slowest flow among those that run a gradient
    let pump = points
        .iter()
        .filter(|(_, p)| p.len() >= 2)
        .min_by(|a, b| {
            let f = |name: &String| flows.get(name).map(|(v, u)| flow_ul_min(*v, u)).filter(|f| *f > 0.0).unwrap_or(f64::MAX);
            f(a.0).total_cmp(&f(b.0))
        })
        .map(|(name, _)| name.clone())?;
    let mut gradient = points.remove(&pump).unwrap_or_default();
    gradient.sort_by(|a, b| a[0].total_cmp(&b[0]));
    gradient.dedup_by(|b, a| a[0] == b[0] && a[1] == b[1]);
    if gradient.len() < 2 {
        return None;
    }
    lc.flow = flows.get(&pump).map(|(v, u)| format!("{v} {u}").trim().to_string());
    lc.pump = Some(pump);
    lc.gradient = gradient;
    Some(lc)
}

/// The MS method's instrument and settings, `[section, setting, value]`
/// (sections `Global`, `MS1`, `MS2`, `MS3`, `Data dependent`); the first
/// value of each wins
pub(crate) fn parse_ms(text: &str) -> (Option<String>, Vec<[String; 3]>) {
    let mut instrument = None;
    let mut section = "Global";
    let mut out: Vec<[String; 3]> = Vec::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() {
            continue;
        }
        if instrument.is_none() {
            if let Some(rest) = l.strip_prefix("Method of ") {
                instrument = Some(rest.trim().to_string());
                continue;
            }
            if let Some(name) = l.strip_suffix(" Method Summary") {
                instrument = Some(name.trim().to_string());
                continue;
            }
        }
        let lower = l.to_ascii_lowercase();
        if lower == "full ms" || lower.starts_with("full ms ") || lower == "full scan" || lower == "scan masterscan" {
            section = "MS1";
            continue;
        }
        if lower.starts_with("dd-ms") || lower.starts_with("ddms") || lower.contains("ddmsnscan") || lower.starts_with("tms2") {
            section = "MS2";
            continue;
        }
        let (key, value) = if let Some(eq) = l.find('=') {
            (l[..eq].trim(), l[eq + 1..].trim())
        } else if let Some(gap) = l.find("  ") {
            (l[..gap].trim(), l[gap..].trim())
        } else {
            continue;
        };
        if key.eq_ignore_ascii_case("MSn Level") {
            section = match value {
                "1" => "MS1",
                "2" => "MS2",
                "3" => "MS3",
                _ => section,
            };
            continue;
        }
        let Some((label, unit, global)) = setting(key) else { continue };
        let value = value.trim();
        if value.is_empty() || value == "―" || value == "-" {
            continue;
        }
        // Q Exactive's tolerance table has a `Dynamic Exclusion  10.0 ppm` row too
        if label == "Dynamic exclusion" && value.ends_with("ppm") {
            continue;
        }
        let value = if !unit.is_empty() && value.parse::<f64>().is_ok() {
            format!("{value} {unit}")
        } else {
            value.to_string()
        };
        let at = match global {
            Some(fixed) => fixed,
            None if section == "Global" => continue,
            None => section,
        };
        if !out.iter().any(|f| f[0] == at && f[1] == label) {
            out.push([at.to_string(), label.to_string(), value]);
        }
    }
    (instrument, out)
}

/// A method key's label, the unit of a bare number, and its fixed section
fn setting(key: &str) -> Option<(&'static str, &'static str, Option<&'static str>)> {
    let k = key.to_ascii_lowercase();
    let k = k.trim();
    Some(match k {
        "method duration (min)" | "method duration" => ("Method duration", "min", Some("Global")),
        "cycle time (sec)" | "cycle time (s)" | "cycle time" => ("Cycle time", "s", Some("Global")),
        "spray voltage: positive ion (v)" | "spray voltage (v)" | "spray voltage" | "static spray voltage" => {
            ("Spray voltage", "V", Some("Global"))
        }
        "ion transfer tube temp (°c)" | "capillary temperature" | "capillary temp. (°c)" | "ion transfer tube temp" => {
            ("Ion transfer tube", "°C", Some("Global"))
        }
        "ion source type" => ("Ion source", "", Some("Global")),
        "faims mode" => ("FAIMS", "", Some("Global")),
        "chrom. peak width (fwhm)" => ("Expected peak width", "s", Some("Global")),
        "number of dependent scans" | "topn" | "loop count" => ("Top N", "", Some("Data dependent")),
        "exclusion duration (s)" | "dynamic exclusion" => ("Dynamic exclusion", "s", Some("Data dependent")),
        "include charge state(s)" | "charge exclusion" => ("Charge states", "", Some("Data dependent")),
        "intensity threshold" | "minimum intensity" => ("Intensity threshold", "", Some("Data dependent")),
        "orbitrap resolution" | "resolution" => ("Resolution", "", None),
        "scan range (m/z)" | "scan range" => ("Scan range", "m/z", None),
        "maximum injection time (ms)" | "maximum it" => ("Max. injection time", "ms", None),
        "agc target" | "normalized agc target (%)" | "normalized agc target" => ("AGC target", "", None),
        "isolation window" | "isolation window (m/z)" => ("Isolation window", "m/z", None),
        "collision energy (%)" | "hcd collision energy (%)" | "hcd collision energies (%)" | "normalized collision energy (%)" => {
            ("Collision energy", "%", None)
        }
        "(n)ce / stepped (n)ce" | "collision energy" | "nce" => ("Collision energy", "", None),
        "activationtype" | "activation type" => ("Activation", "", None),
        "detector type" => ("Detector", "", None),
        "datatype" | "spectrum data type" => ("Data type", "", None),
        _ => return None,
    })
}

#[cfg(test)]
mod test {
    use super::*;

    const LC: &str = "Name: New Instrument Method\nRun time: 162.000 [min]\nInstrument: RSLC-10 on pc-1\n\
---- Script ----\ninitial     Instrument Setup\n\
            PumpModule.LoadingPump.MaximumFlowRampUp: 14 [µl/min²]\n\
            ColumnOven.Temperature.Nominal: 30.0 [°C]\n\
0.000 [min] Run\n\
            PumpModule.LoadingPump.Flow.Nominal: 25.000 [µl/min]\n\
            PumpModule.LoadingPump.%B.Value: 0.0 [%]\n\
            PumpModule.NC_Pump.Flow.Nominal: 0.230 [µl/min]\n\
            PumpModule.NC_Pump.%B.Value: 2.0 [%]\n\
10.000 [min]\n\
            PumpModule.NC_Pump.%B.Value: 2.0 [%]\n\
75.000 [min]\n\
            PumpModule.LoadingPump.%B.Value: 0.0 [%]\n\
130.000 [min]\n\
            PumpModule.NC_Pump.%B.Value: 40.0 [%]\n\
135.000 [min]\n\
            PumpModule.NC_Pump.%B.Value: 95.0 [%]\n";

    #[test]
    fn the_gradient_is_the_nano_pumps() {
        let lc = parse_lc(LC).unwrap();
        assert_eq!(lc.pump.as_deref(), Some("NC_Pump"));
        assert_eq!(lc.gradient, vec![[0.0, 2.0], [10.0, 2.0], [130.0, 40.0], [135.0, 95.0]]);
        assert_eq!(lc.flow.as_deref(), Some("0.23 µl/min"));
        assert_eq!(lc.oven.as_deref(), Some("30 °C"));
        assert_eq!(lc.run_time, Some(162.0));
        assert_eq!(lc.system.as_deref(), Some("RSLC-10"));
        assert!(parse_lc("Resolution  120,000").is_none());
    }

    #[test]
    fn q_exactive_settings_by_scan() {
        let text = "Method of Q Exactive HF-X\nGlobal Settings\nMethod duration          140.00 min\n\
Full MS\nMicroscans      1\nResolution         120,000\nAGC target        1e6\nMaximum IT        60 ms\n\
Scan range        350 to 1600 m/z\ndd-MS² / dd-SIM\nResolution        30,000\nTopN          15\n\
Isolation window    1.0 m/z\n(N)CE / stepped (N)CE     nce: 21, 27, 33\nDynamic exclusion     30.0 s\n";
        let text = format!("Customized Tolerances (+/-)\nDynamic Exclusion        10.0 ppm\n{text}");
        let (instrument, facts) = parse_ms(&text);
        assert_eq!(instrument.as_deref(), Some("Q Exactive HF-X"));
        let get = |s: &str, k: &str| facts.iter().find(|f| f[0] == s && f[1] == k).map(|f| f[2].clone());
        assert_eq!(get("Global", "Method duration").as_deref(), Some("140.00 min"));
        assert_eq!(get("MS1", "Resolution").as_deref(), Some("120,000"));
        assert_eq!(get("MS1", "Max. injection time").as_deref(), Some("60 ms"));
        assert_eq!(get("MS2", "Resolution").as_deref(), Some("30,000"));
        assert_eq!(get("MS2", "Collision energy").as_deref(), Some("nce: 21, 27, 33"));
        assert_eq!(get("Data dependent", "Top N").as_deref(), Some("15"));
        assert_eq!(get("Data dependent", "Dynamic exclusion").as_deref(), Some("30.0 s"));
    }

    #[test]
    fn tribrid_settings_by_msn_level() {
        let text = "Orbitrap Fusion Lumos Method Summary\nGlobal Settings\n\tMethod Duration (min)= 90\n\
\tSpray Voltage: Positive Ion (V) = 2600\n\t\tScan MasterScan\n\t\t\tMSn Level = 1\n\t\t\tOrbitrap Resolution = 120K\n\
\t\t\tMaximum Injection Time (ms) = 50\n\t\tFilter DynamicExclusion\n\t\t\tExclusion duration (s) = 120\n\
\t\tScan ddMSnScan\n\t\t\tMSn Level = 2\n\t\t\tIsolation Window = 0.7\n\t\t\tCollision Energy (%) = 35\n\
\t\t\tDetector Type = IonTrap\n";
        let (instrument, facts) = parse_ms(text);
        assert_eq!(instrument.as_deref(), Some("Orbitrap Fusion Lumos"));
        let get = |s: &str, k: &str| facts.iter().find(|f| f[0] == s && f[1] == k).map(|f| f[2].clone());
        assert_eq!(get("Global", "Method duration").as_deref(), Some("90 min"));
        assert_eq!(get("Global", "Spray voltage").as_deref(), Some("2600 V"));
        assert_eq!(get("MS1", "Resolution").as_deref(), Some("120K"));
        assert_eq!(get("MS2", "Isolation window").as_deref(), Some("0.7 m/z"));
        assert_eq!(get("MS2", "Collision energy").as_deref(), Some("35 %"));
        assert_eq!(get("Data dependent", "Dynamic exclusion").as_deref(), Some("120 s"));
    }

    /// Two MS methods in one file (an older one left in the header): the one
    /// as long as the run
    #[test]
    fn the_method_as_long_as_the_run() {
        let method = |minutes: u32| {
            format!("Orbitrap Fusion Lumos Method Summary\nMethod Duration (min)= {minutes}\nMSn Level = 1\nOrbitrap Resolution = 120K\nMaximum Injection Time (ms) = 50\n")
        };
        let blocks = vec![method(45), method(90)];
        let m = from_blocks(&blocks, Some(89.9));
        assert!(m.ms.iter().any(|f| f[1] == "Method duration" && f[2] == "90 min"), "{:?}", m.ms);
        let m = from_blocks(&blocks, None);
        assert!(m.ms.iter().any(|f| f[1] == "Method duration" && f[2] == "45 min"), "the first without a run length");
    }

    #[test]
    fn utf16_text_is_found_in_bytes() {
        let mut bytes = vec![0u8, 1, 2, 3, 4];
        let text = "Method of Q Exactive\r\nResolution    70,000\r\n<xml a=\"1\"/>\r\n".repeat(4);
        for u in text.encode_utf16() {
            bytes.extend(u.to_le_bytes());
        }
        bytes.extend([0, 0, 0xff, 0xfe]);
        let blocks = utf16_blocks(&bytes, 40);
        assert_eq!(blocks.len(), 1, "{blocks:?}");
        assert!(blocks[0].starts_with("Method of Q Exactive\nResolution    70,000"));
        assert!(!blocks[0].contains("<xml"));
    }
}
