//! An XNova results folder in the raw-data viewer: its runs (found again
//! when they moved), its tables, the identifications drawn over the heat
//! maps, and the panels of one PSM or CSM in its raw data.

use super::envelope::averagine;
use super::run::{Level, Run, TraceRequest, NEUTRON, PROTON};
use super::table::Table;
use crate::viewer::mobiligram::{class_of, Class};
use crate::viewer::model::{annotate, Kind, Match, Model, Peaks, Results, Series};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, RwLock};

/// The tables the viewer offers, in this order, when the folder has them
pub const TABLE_FILES: [&str; 7] = [
    "crosslinks_FDRfiltered.sage.tsv",
    "crosslinks.sage.tsv",
    "crosslinks_unique.csv",
    "crosslinks_CSMs.csv",
    "results.sage.tsv",
    "peptides.sage.tsv",
    "proteins.sage.tsv",
];

/// A searched spectrum file and where it is now
#[derive(Clone, Debug)]
pub struct RunFile {
    pub name: String,
    /// where the search read it
    pub searched: String,
    /// where it is now (none: not found)
    pub path: Option<PathBuf>,
    /// a timsTOF `.d` run or a Thermo `.raw` file (the viewer reads no others)
    pub tims: bool,
}

pub struct Folder {
    pub id: u32,
    pub path: PathBuf,
    pub name: String,
    pub model: Arc<Results>,
    runs: RwLock<Vec<RunFile>>,
    pub table_files: Vec<String>,
    tables: Mutex<HashMap<String, Arc<Table>>>,
    /// (file, scan) -> matches (indices into `model.matches`)
    by_spectrum: HashMap<(String, String), Vec<usize>>,
    /// MS2 readers with the search's processing, per run
    ms2: Mutex<HashMap<String, Arc<sage_cloudpath::tdf::TdfSpectra>>>,
}

/// How a match's panels are drawn
#[derive(Clone, Copy, Debug)]
pub struct PanelSettings {
    /// m/z window of each isotope, ppm either side
    pub ppm: f64,
    /// XIC: seconds either side of the match
    pub rt_window: f64,
    /// isotope peaks traced
    pub isotopes: usize,
    pub model: Model,
}

impl Default for PanelSettings {
    fn default() -> Self {
        PanelSettings { ppm: 15.0, rt_window: 90.0, isotopes: 4, model: Model::CidHcd }
    }
}

fn url_to_path(text: &str) -> Option<PathBuf> {
    match url::Url::parse(text) {
        Ok(u) if u.scheme() == "file" => u.to_file_path().ok(),
        Ok(_) => None,
        Err(_) => Some(PathBuf::from(text)),
    }
}

/// The run's id of a spectrum: a timsTOF precursor id, or a Thermo native
/// id's scan number
fn spectrum_number(scan: &str) -> Option<usize> {
    scan.parse::<usize>().ok().or_else(|| sage_cloudpath::thermoraw::scan_number(scan).map(|n| n as usize))
}

/// m/z of a neutral mass at a charge
fn mz_of(mass: f64, charge: u8) -> f64 {
    let z = charge.max(1) as f64;
    (mass + z * PROTON) / z
}

fn series_name(s: Series) -> String {
    match s {
        Series::Stub(j) => format!("stub{j}"),
        other => other.name().to_string(),
    }
}

impl Folder {
    /// Read a results folder: `results.json`, its matches and FASTA (as the
    /// Annotated spectra tab reads them)
    pub fn load(path: &Path, id: u32) -> Result<Folder, String> {
        let model = Results::load(path)?;
        let runs = model
            .spectrum_files()
            .into_iter()
            .map(|(name, searched)| {
                use sage_cloudpath::util::FileFormat;
                let tims = matches!(FileFormat::from(searched.as_str()), FileFormat::TDF | FileFormat::ThermoRaw);
                let path = url_to_path(&searched).filter(|p| p.exists());
                RunFile { name, searched, path, tims }
            })
            .collect();
        let mut by_spectrum: HashMap<(String, String), Vec<usize>> = HashMap::new();
        for (i, m) in model.matches.iter().enumerate() {
            by_spectrum.entry((m.file.clone(), m.scan.clone())).or_default().push(i);
        }
        let table_files = TABLE_FILES.iter().filter(|f| path.join(f).is_file()).map(|f| f.to_string()).collect();
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| path.display().to_string());
        Ok(Folder {
            id,
            path: path.to_path_buf(),
            name,
            model: Arc::new(model),
            runs: RwLock::new(runs),
            table_files,
            tables: Mutex::new(HashMap::new()),
            by_spectrum,
            ms2: Mutex::new(HashMap::new()),
        })
    }

    pub fn runs(&self) -> Vec<RunFile> {
        self.runs.read().map(|r| r.clone()).unwrap_or_default()
    }

    pub fn run_path(&self, name: &str) -> Option<PathBuf> {
        self.runs.read().ok()?.iter().find(|r| r.name == name).and_then(|r| r.path.clone())
    }

    /// Look for the runs that were not found in `dir` (and its subfolders, one
    /// level down); returns how many were found
    pub fn locate(&self, dir: &Path) -> usize {
        let mut found = 0;
        let Ok(mut runs) = self.runs.write() else { return 0 };
        let subfolders: Vec<PathBuf> = std::fs::read_dir(dir)
            .map(|d| d.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect())
            .unwrap_or_default();
        for run in runs.iter_mut().filter(|r| r.path.is_none()) {
            let candidates = std::iter::once(dir.join(&run.name))
                .chain(subfolders.iter().map(|s| s.join(&run.name)))
                .chain((dir.file_name().map(|n| n.to_string_lossy() == run.name.as_str()) == Some(true)).then(|| dir.to_path_buf()));
            if let Some(p) = candidates.into_iter().find(|p| p.exists()) {
                run.path = Some(p);
                found += 1;
            }
        }
        if found > 0 {
            if let Ok(mut ms2) = self.ms2.lock() {
                ms2.clear();
            }
        }
        found
    }

    /// A table of the folder, read on first use
    pub fn table(&self, file: &str) -> Result<Arc<Table>, String> {
        if !self.table_files.iter().any(|f| f == file) {
            return Err(format!("{file}: not a table of {}", self.name));
        }
        if let Some(t) = self.tables.lock().map_err(|e| e.to_string())?.get(file) {
            return Ok(t.clone());
        }
        // read without holding the lock (a large table takes seconds)
        let table = Arc::new(Table::read(&self.path.join(file))?);
        Ok(self.tables.lock().map_err(|e| e.to_string())?.entry(file.to_string()).or_insert(table).clone())
    }

    /// The best match of a spectrum: a crosslink (or a linear peptide), the
    /// named peptides when given, else targets first, then the lowest q-value
    pub fn find_match(&self, file: &str, scan: &str, crosslinks: bool, peptides: Option<(&str, &str)>) -> Option<&Match> {
        let candidates = self.by_spectrum.get(&(file.to_string(), scan.to_string()))?;
        let mut matches: Vec<&Match> = candidates
            .iter()
            .map(|&i| &self.model.matches[i])
            .filter(|m| (m.kind != Kind::Linear) == crosslinks)
            .collect();
        if let Some((a, b)) = peptides {
            let named: Vec<&Match> = matches
                .iter()
                .copied()
                .filter(|m| (m.peptide == a && m.partner == b) || (m.peptide == b && m.partner == a))
                .collect();
            if !named.is_empty() {
                matches = named;
            }
        }
        matches.sort_by(|x, y| y.target.cmp(&x.target).then(x.spectrum_q.total_cmp(&y.spectrum_q)).then(x.rank.cmp(&y.rank)));
        matches.first().copied()
    }

    /// The row of the main table (crosslinks or linear peptides) holding a
    /// spectrum's match
    pub fn find_row(&self, file: &str, scan: &str, crosslinks: bool) -> Option<(String, usize)> {
        let name = if crosslinks { "crosslinks.sage.tsv" } else { "results.sage.tsv" };
        let table = self.table(name).ok()?;
        let link = table.link.clone()?;
        let rows: Vec<usize> =
            (0..table.rows).filter(|&r| table.columns[link.file].text(r) == file && table.columns[link.scan].text(r) == scan).collect();
        // the target, best ranked
        let best = rows
            .iter()
            .copied()
            .min_by_key(|&r| (table.value(r, "label").as_deref() != Some("1"), table.number(r, "rank").unwrap_or(1.0) as i64))?;
        Some((name.to_string(), best))
    }

    /// The identifications of one run, for the heat maps: rank-1 matches at
    /// their precursor (RT in minutes, m/z, 1/K0), with what they were
    /// identified as at 1%
    pub fn ids(&self, run_name: &str) -> Value {
        let mut best: HashMap<&str, (Class, &Match)> = HashMap::new();
        for m in self.model.matches.iter().filter(|m| m.file == run_name && m.rank == 1) {
            let class = class_of(m);
            let better = match best.get(m.scan.as_str()) {
                None => true,
                Some((c, old)) => (class, std::cmp::Reverse(m.spectrum_q.to_bits())) > (*c, std::cmp::Reverse(old.spectrum_q.to_bits())),
            };
            if better {
                best.insert(&m.scan, (class, m));
            }
        }
        let mut points: Vec<(Class, &Match)> = best.into_values().collect();
        points.sort_by_key(|p| p.0);
        let (mut rt, mut mz, mut im, mut class, mut q, mut scan, mut charge, mut title) =
            (vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
        for (c, m) in points {
            if m.expmass <= 0.0 || m.charge == 0 {
                continue;
            }
            rt.push(m.rt as f64);
            mz.push((mz_of(m.expmass as f64, m.charge) * 1e5).round() / 1e5);
            im.push(m.ion_mobility.map(|v| v as f64));
            class.push(Class::ALL.iter().position(|x| *x == c).unwrap_or(0));
            q.push(m.spectrum_q);
            scan.push(m.scan.clone());
            charge.push(m.charge);
            title.push(if c == Class::Unidentified { String::new() } else { m.title() });
        }
        json!({
            "classes": Class::ALL.iter().map(|c| c.label()).collect::<Vec<_>>(),
            "rt": rt, "mz": mz, "im": im, "class": class, "q": q, "scan": scan, "charge": charge, "title": title,
        })
    }

    /// MS2 spectrum of a precursor as the search read it (its processing)
    fn ms2_peaks(&self, run: &Run, file: &str, scan: &str) -> Result<Peaks, String> {
        let id = spectrum_number(scan).ok_or_else(|| format!("{file}: {scan} is not a spectrum id of this run"))?;
        // Thermo: read as the search reads it (no processing settings)
        if !run.mobility {
            let s = run.ms2_spectrum(id)?;
            let precursor = s.precursors.first();
            let peaks = Peaks {
                mz: s.mz.iter().map(|&x| x as f64).collect(),
                precursor_mz: precursor.map(|p| p.mz as f64),
                ion_mobility: None,
                intensity: s.intensity,
            };
            // with the mass errors the search took off this file, if any
            return Ok(self.model.recalibrate(file, peaks));
        }
        let reader = {
            let mut readers = self.ms2.lock().map_err(|e| e.to_string())?;
            match readers.get(file) {
                Some(r) => r.clone(),
                None => {
                    let r = Arc::new(
                        sage_cloudpath::tdf::TdfSpectra::open(&run.path, 0, self.model.bruker_config())
                            .map_err(|e| format!("{file}: {e}"))?,
                    );
                    readers.insert(file.to_string(), r.clone());
                    r
                }
            }
        };
        let s = reader.read(&[id]).into_iter().next().ok_or_else(|| format!("{file}: no spectrum {scan}"))?;
        let precursor = s.precursors.first();
        let peaks = Peaks {
            mz: s.mz.iter().map(|&x| x as f64).collect(),
            precursor_mz: precursor.map(|p| p.mz as f64),
            ion_mobility: precursor.and_then(|p| p.inverse_ion_mobility),
            intensity: s.intensity,
        };
        Ok(self.model.recalibrate(file, peaks))
    }

    /// The panels of one PSM or CSM (a row of a table) in its raw data
    pub fn panel(&self, run: &Run, table: &Table, row: usize, settings: PanelSettings) -> Result<Value, String> {
        let (file, scan) = table.spectrum_of(row).ok_or("this table's rows do not point at spectra")?;
        let link = table.link.clone().ok_or("no spectrum columns")?;
        let peptides = link.peptide.map(|c| {
            let partner = link.partner.map(|p| table.columns[p].text(row)).unwrap_or_default();
            (table.columns[c].text(row), partner)
        });
        let m = self
            .find_match(&file, &scan, link.crosslinks, peptides.as_ref().map(|(a, b)| (a.as_str(), b.as_str())))
            .ok_or_else(|| format!("no match for {file} scan {scan} in the results"))?;
        // the peak along 1/K0, from the row (or the main table's)
        let number = |names: &[&str]| names.iter().find_map(|n| table.number(row, n));
        let im_start = number(&["ion_mobility_start", "Ion mobility start [1/K0]", "Best CSM ion mobility start [1/K0]"]);
        let im_end = number(&["ion_mobility_end", "Ion mobility end [1/K0]", "Best CSM ion mobility end [1/K0]"]);
        let im_fwhm = number(&["ion_mobility_fwhm", "Ion mobility FWHM [1/K0]", "Best CSM ion mobility FWHM [1/K0]"]);
        let ccs = number(&["ccs", "CCS [A^2]", "Best CSM CCS [A^2]"]);
        let rt_predicted = number(&["rt_predicted", "predicted_rt"]);

        let z = m.charge.max(1);
        let exp_mz = mz_of(m.expmass as f64, z);
        let calc_mz = mz_of(m.calcmass as f64, z);
        let instrument_mz = number(&["instrument_mz", "Instrument m/z", "Best CSM instrument m/z"]);
        let id = spectrum_number(&scan).ok_or_else(|| format!("{scan} is not a spectrum id of this run"))?;
        let precursor = run.precursor(id).cloned();
        let parent = precursor.as_ref().map(|p| p.parent);
        let apex_im = match (&precursor, m.ion_mobility) {
            (_, Some(v)) if v > 0.0 => v as f64,
            (Some(p), _) => run.one_over_k0(p.parent, p.scan),
            _ => f64::NAN,
        };
        let windows = run.windows.get(&id).cloned().unwrap_or_default();
        // the 1/K0 gate: the fitted peak, else the PASEF window, else +-0.02
        // (none without ion mobility: Thermo)
        let gate = if !run.mobility {
            None
        } else {
            Some(match (im_start, im_end) {
                (Some(a), Some(b)) if b > a => (a, b),
                _ => match windows.first() {
                    Some(w) => {
                        let (a, b) = (run.one_over_k0(w.frame, w.scan_end as f64), run.one_over_k0(w.frame, w.scan_begin as f64));
                        (a.min(b), a.max(b))
                    }
                    None => (apex_im - 0.02, apex_im + 0.02),
                },
            })
        };
        let gate_json = gate.map(|(a, b)| vec![a, b]);
        let rt_s = parent.and_then(|p| run.frame(p)).map(|f| f.rt).unwrap_or(m.rt as f64 * 60.0);
        let ppm = |mz: f64| mz * settings.ppm * 1e-6;
        let isotopes: Vec<f64> = (0..settings.isotopes.max(1)).map(|k| exp_mz + k as f64 * NEUTRON / z as f64).collect();

        // MS1: the parent frame within the gate, around the precursor
        let theory = averagine(m.calcmass as f64, settings.isotopes.max(1) + 2);
        let ms1 = match parent {
            Some(parent) => {
                let scans = gate.and_then(|g| run.scans_of(parent, g));
                let window = (exp_mz - 2.0, exp_mz + (settings.isotopes as f64 + 2.0) / z as f64 + 1.0);
                let (mzs, ints) = run.frame_spectrum(parent, scans, Some(window))?;
                let observed: Vec<f64> = (0..theory.len())
                    .map(|k| {
                        let c = exp_mz + k as f64 * NEUTRON / z as f64;
                        mzs.iter().zip(&ints).filter(|(&x, _)| (x - c).abs() <= ppm(c)).map(|(_, &v)| v as f64).fold(0.0, f64::max)
                    })
                    .collect();
                // the envelope scaled to the observed peaks (least squares)
                let (num, den) = observed.iter().zip(&theory).fold((0.0, 0.0), |(n, d), (&o, &t)| (n + o * t, d + t * t));
                let scale = if den > 0.0 { num / den } else { 0.0 };
                let isolation = windows.first().map(|w| (w.isolation_mz - w.isolation_width / 2.0, w.isolation_mz + w.isolation_width / 2.0));
                json!({
                    "frame": parent, "rt": rt_s / 60.0, "scans": scans, "gate": gate_json,
                    "mz": mzs, "intensity": ints,
                    "isotopes": theory.iter().enumerate().map(|(k, &t)| json!({
                        "mz": exp_mz + k as f64 * NEUTRON / z as f64, "theory": t * scale, "observed": observed[k],
                    })).collect::<Vec<_>>(),
                    "isolation": isolation.map(|(a, b)| vec![a, b]),
                })
            }
            None => json!({"error": format!("precursor {id} is not in {}", run.name)}),
        };

        // XIC: each isotope, gated to the peak along 1/K0
        let traces = run.traces(&TraceRequest {
            windows: isotopes.iter().map(|&c| (c - ppm(c), c + ppm(c))).collect(),
            level: Level::Ms1,
            rt: (rt_s - settings.rt_window, rt_s + settings.rt_window),
            frames: None,
            im: gate,
            im_range: run.im_range,
            im_bins: 1,
            slice: None,
            floor: 0.0,
            precursor: None,
            window_group: None,
        });
        let mut marks: Vec<Value> = windows
            .iter()
            .filter_map(|w| run.frame(w.frame))
            .map(|f| json!({"rt": f.rt / 60.0, "kind": "ms2", "label": "MS2 of this precursor"}))
            .collect();
        // the same peptide(s) identified elsewhere in this run
        let same = |o: &Match| {
            o.kind == m.kind && ((o.peptide == m.peptide && o.partner == m.partner) || (o.peptide == m.partner && o.partner == m.peptide))
        };
        let evidence: Vec<&Match> = {
            let mut e: Vec<&Match> = self.model.matches.iter().filter(|o| o.target && o.rank == 1 && same(o)).collect();
            e.sort_by(|a, b| a.spectrum_q.total_cmp(&b.spectrum_q));
            e
        };
        for o in evidence.iter().filter(|o| o.file == m.file && o.scan != m.scan && o.spectrum_q <= 0.05) {
            marks.push(json!({"rt": o.rt, "kind": "id", "label": format!("scan {} (q {:.3})", o.scan, o.spectrum_q), "scan": o.scan}));
        }
        let xic = match traces {
            Ok(t) => json!({
                "rt": t.rt.iter().map(|s| s / 60.0).collect::<Vec<_>>(),
                "series": t.xic,
                "labels": (0..isotopes.len()).map(|k| format!("M+{k}")).collect::<Vec<_>>(),
                "gate": gate_json,
                "marks": marks,
                "rt_predicted": rt_predicted,
                "rt_id": m.rt,
            }),
            Err(e) => json!({"error": e}),
        };

        // mobilogram: the parent frame, all isotopes, +-0.05 1/K0 around the apex
        let mobilogram = match parent.filter(|_| apex_im.is_finite() && run.mobility) {
            Some(parent) => {
                let range = (apex_im - 0.05, apex_im + 0.05);
                let bins = run.scans_of(parent, range).map(|(a, b)| b - a + 1).unwrap_or(100).max(20);
                let t = run.traces(&TraceRequest {
                    windows: isotopes.iter().map(|&c| (c - ppm(c), c + ppm(c))).collect(),
                    level: Level::Ms1,
                    rt: (f64::MIN, f64::MAX),
                    frames: Some(vec![parent]),
                    im: None,
                    im_range: range,
                    im_bins: bins,
                    slice: None,
                    floor: 0.0,
                    precursor: None,
                    window_group: None,
                });
                match t {
                    Ok(t) => {
                        let y: Vec<f64> = (0..t.im.len()).map(|b| t.mobilogram.iter().map(|w| w[b]).sum()).collect();
                        let gauss = match (im_start, im_end, im_fwhm) {
                            (Some(a), Some(b), Some(f)) if f > 0.0 => {
                                let (centre, sigma) = ((a + b) / 2.0, f / 2.354_820_045);
                                let g: Vec<f64> = t.im.iter().map(|x| (-(x - centre).powi(2) / (2.0 * sigma * sigma)).exp()).collect();
                                let (num, den) = y.iter().zip(&g).fold((0.0, 0.0), |(n, d), (&o, &v)| (n + o * v, d + v * v));
                                let amplitude = if den > 0.0 { num / den } else { 0.0 };
                                json!({"centre": centre, "sigma": sigma, "start": a, "end": b, "fwhm": f,
                                       "y": g.iter().map(|v| v * amplitude).collect::<Vec<_>>()})
                            }
                            _ => Value::Null,
                        };
                        json!({"im": t.im, "y": y, "apex": apex_im, "gauss": gauss, "frame": parent})
                    }
                    Err(e) => json!({"error": e}),
                }
            }
            None if !run.mobility => json!({"error": "No ion mobility: this run has none (Thermo)."}),
            None => json!({"error": "no parent frame"}),
        };

        // MS2, annotated as the Annotated spectra tab does
        let ms2 = match self.ms2_peaks(run, &file, &scan) {
            Ok(peaks) => {
                let proforma = self.model.proforma(m);
                let link = self.model.link(m);
                match annotate(&peaks, &proforma, m.charge, settings.model, self.model.fragment_tol, link.as_ref()) {
                    Ok(a) => json!({
                        "proforma": a.proforma,
                        "precursor_mz": peaks.precursor_mz,
                        "explained_peaks": a.explained_peaks,
                        "explained_intensity": a.explained_intensity,
                        "peaks": a.peaks.iter().map(|p| {
                            let first = p.labels.first();
                            json!([p.mz, p.intensity,
                                   p.labels.iter().map(|l| l.text.clone()).collect::<Vec<_>>().join(", "),
                                   first.map(|l| series_name(l.series)).unwrap_or_default(),
                                   first.map(|l| l.peptide).unwrap_or(0)])
                        }).collect::<Vec<_>>(),
                        "coverage": a.coverage.iter().map(|c| json!({"residues": c.residues, "n": c.n_term, "c": c.c_term})).collect::<Vec<_>>(),
                    }),
                    Err(e) => json!({
                        "error": format!("annotation: {e}"),
                        "precursor_mz": peaks.precursor_mz,
                        "peaks": peaks.mz.iter().zip(&peaks.intensity).map(|(&x, &y)| json!([x, y, "", "", 0])).collect::<Vec<_>>(),
                    }),
                }
            }
            Err(e) => json!({"error": e}),
        };

        let evidence: Vec<Value> = evidence
            .iter()
            .take(300)
            .map(|o| {
                json!({"file": o.file, "scan": o.scan, "rt": o.rt, "im": o.ion_mobility, "charge": o.charge,
                       "score": o.score, "spectrum_q": o.spectrum_q, "q": o.q, "this": o.file == m.file && o.scan == m.scan})
            })
            .collect();

        Ok(json!({
            "match": {
                "title": m.title(), "kind": format!("{:?}", m.kind), "class": class_of(m).label(),
                "peptide": m.peptide, "partner": m.partner, "proteins": m.proteins,
                "file": m.file, "scan": m.scan, "charge": m.charge, "rt": m.rt,
                "exp_mz": exp_mz, "calc_mz": calc_mz, "instrument_mz": instrument_mz,
                "ppm": (exp_mz - calc_mz) / calc_mz * 1e6,
                "im": m.ion_mobility, "im_start": im_start, "im_end": im_end, "im_fwhm": im_fwhm, "ccs": ccs,
                "score": m.score, "spectrum_q": m.spectrum_q, "q": m.q, "target": m.target,
                "table": table.file, "row": row, "run_found": true,
            },
            "precursor": precursor.as_ref().map(|p| json!({
                "id": p.id, "parent": p.parent, "apex_scan": p.scan, "apex_im": run.one_over_k0(p.parent, p.scan),
                "mono_mz": p.mono_mz, "largest_mz": p.largest_mz, "charge": p.charge, "intensity": p.intensity,
                "windows": windows.iter().map(|w| json!({
                    "frame": w.frame, "rt": run.frame(w.frame).map(|f| f.rt / 60.0),
                    "scan_begin": w.scan_begin, "scan_end": w.scan_end,
                    "isolation_mz": w.isolation_mz, "isolation_width": w.isolation_width, "ce": w.collision_energy,
                })).collect::<Vec<_>>(),
            })),
            "ms1": ms1,
            "xic": xic,
            "mobilogram": mobilogram,
            "ms2": ms2,
            "evidence": evidence,
        }))
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use std::time::Instant;

    /// A real results folder (`XNOVA_RAWVIEW_RESULTS`, timsTOF or Thermo runs
    /// where the search read them): the panels of a CSM and of a linear PSM,
    /// its IDs
    #[test]
    #[ignore]
    fn real_results() {
        let Some(folder) = std::env::var_os("XNOVA_RAWVIEW_RESULTS") else { return };
        let t = Instant::now();
        let f = Folder::load(Path::new(&folder), 1).unwrap();
        println!("{}: {} matches, {} runs in {} ms", f.name, f.model.matches.len(), f.runs().len(), t.elapsed().as_millis());
        assert!(f.runs().iter().any(|r| r.path.is_some() && r.tims));
        for file in ["crosslinks_FDRfiltered.sage.tsv", "results.sage.tsv"] {
            if !f.table_files.iter().any(|t| t == file) {
                continue;
            }
            let table = f.table(file).unwrap();
            // the first target row whose run is here
            let row = (0..table.rows)
                .find(|&r| {
                    table.value(r, "label").as_deref() == Some("1")
                        && table.spectrum_of(r).and_then(|(name, _)| f.run_path(&name)).is_some()
                })
                .unwrap();
            let (name, scan) = table.spectrum_of(row).unwrap();
            let run = Run::open(&f.run_path(&name).unwrap()).unwrap();
            let t = Instant::now();
            let p = f.panel(&run, &table, row, PanelSettings::default()).unwrap();
            println!(
                "{file} row {row}: {} ({name} scan {scan}): {} ms, MS2 {} peaks, {} explained, {} other spectra",
                p["match"]["title"],
                t.elapsed().as_millis(),
                p["ms2"]["peaks"].as_array().map_or(0, |a| a.len()),
                p["ms2"]["explained_peaks"],
                p["evidence"].as_array().map_or(0, |a| a.len()),
            );
            for part in ["ms1", "xic", "mobilogram", "ms2"] {
                // Thermo: no mobilogram, and no 1/K0 gate
                if part == "mobilogram" && !run.mobility {
                    assert!(p[part]["error"].as_str().is_some_and(|e| e.starts_with("No ion mobility")), "{}", p[part]);
                    assert!(p["ms1"]["gate"].is_null() && p["xic"]["gate"].is_null());
                    continue;
                }
                assert!(p[part].get("error").is_none(), "{part}: {}", p[part]["error"]);
            }
            assert!(p["ms2"]["peaks"].as_array().unwrap().len() > 10);
            assert!(p["xic"]["series"][0].as_array().unwrap().iter().any(|v| v.as_f64().unwrap() > 0.0));
            if run.mobility {
                assert!(p["mobilogram"]["y"].as_array().unwrap().iter().any(|v| v.as_f64().unwrap() > 0.0));
            }
            assert_eq!(p["match"]["scan"], scan.as_str());
            // its spectrum's row in the main table, found back
            assert!(f.find_row(&name, &scan, file.starts_with("crosslinks")).is_some());
            // and the run's identifications
            let ids = f.ids(&name);
            assert!(ids["scan"].as_array().unwrap().iter().any(|s| s.as_str() == Some(scan.as_str())));
        }
    }
}
