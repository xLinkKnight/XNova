//! The user guide in `docs/`: its pictures (dark theme) and the table of
//! every option on each tab, drawn from the window itself with the example
//! data (replicate 1 of the DSSO ribosome library, PXD029252). The tables are
//! the settings' own tooltips, so the guide says what the program says.
//!
//! Steps, with `SAGE_GUI_EXAMPLE` = the example folder (the FASTA, the .raw
//! file and XNova unzipped in it) and `SAGE_GUI_GUIDE` = the `docs` folder:
//! 1. `guide_example_config` writes `sage_search.json` there, as Run search
//!    writes it;
//! 2. the search runs with it (`log_end_to_end`, `SAGE_GUI_DARK=1`);
//! 3. `guide_pictures` draws `docs/images/*.png` and puts the tables between
//!    `<!-- options:<tab> -->` and `<!-- /options:<tab> -->` in `docs/*.md`.
//!
//! `cargo test --release -p sage-gui guide_ -- --ignored --test-threads 1`

use super::*;
use egui_kittest::Harness;
use std::cell::RefCell;

/// What a tab drew, in order: its section headings and settings rows
#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    Heading(String),
    Row { label: String, tip: String },
}

thread_local! {
    /// Noted while a guide picture is drawn (see `row` and `heading`)
    static NOTES: RefCell<Option<Vec<Item>>> = const { RefCell::new(None) };
}

pub fn note_heading(text: &str) {
    NOTES.with(|n| {
        if let Some(items) = n.borrow_mut().as_mut() {
            items.push(Item::Heading(text.to_string()));
        }
    });
}

pub fn note_row(label: &str, tip: &str) {
    NOTES.with(|n| {
        if let Some(items) = n.borrow_mut().as_mut() {
            items.push(Item::Row { label: label.to_string(), tip: tip.to_string() });
        }
    });
}

fn start_noting() {
    NOTES.with(|n| *n.borrow_mut() = Some(Vec::new()));
}

fn stop_noting() -> Vec<Item> {
    NOTES.with(|n| n.borrow_mut().take().unwrap_or_default())
}

/// Sections in order, each with its rows (label, tooltip) in order
type Sections = Vec<(String, Vec<(String, String)>)>;

/// Add what one drawing showed to `into`: new sections after the section
/// before them, new rows after the row before them, each label once
fn merge(into: &mut Sections, items: &[Item]) {
    let mut section = String::new();
    let mut previous_section: Option<String> = None;
    let mut previous_row: Option<String> = None;
    for item in items {
        match item {
            Item::Heading(h) => {
                previous_section = Some(section.clone());
                section = h.clone();
                previous_row = None;
            }
            Item::Row { label, tip } => {
                let at = match into.iter().position(|(s, _)| *s == section) {
                    Some(at) => at,
                    None => {
                        let after = previous_section.as_ref().and_then(|p| into.iter().position(|(s, _)| s == p));
                        let at = after.map_or(into.len(), |a| a + 1);
                        into.insert(at, (section.clone(), Vec::new()));
                        at
                    }
                };
                let rows = &mut into[at].1;
                if !rows.iter().any(|(l, _)| l == label) {
                    let after = previous_row.as_ref().and_then(|p| rows.iter().position(|(l, _)| l == p));
                    rows.insert(after.map_or(rows.len(), |a| a + 1), (label.clone(), tip.clone()));
                }
                previous_row = Some(label.clone());
            }
        }
    }
}

/// A table cell: one line, `|` escaped
fn cell(text: &str) -> String {
    let lines: Vec<&str> = text.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
    lines.join("<br>").replace('|', "\\|")
}

/// The tables of one tab, a heading and a table per section
fn tables(sections: &Sections) -> String {
    let mut out = String::new();
    for (section, rows) in sections {
        if rows.is_empty() {
            continue;
        }
        if !section.is_empty() {
            out.push_str(&format!("\n#### {section}\n\n"));
        }
        out.push_str("| Option | What it does |\n|---|---|\n");
        for (label, tip) in rows {
            let label = if label.trim().is_empty() { "(continued)".to_string() } else { format!("**{}**", cell(label)) };
            out.push_str(&format!("| {label} | {} |\n", cell(tip)));
        }
    }
    out
}

/// Put `tables` between the page's markers for `key`
fn fill(page: &Path, key: &str, tables: &str) {
    fill_between(page, &format!("<!-- options:{key} -->"), &format!("<!-- /options:{key} -->"), tables);
}

/// Put `content` between the page's `start` and `end` markers, in the
/// page's own line ends (Git for Windows may check text files out as CRLF)
fn fill_between(page: &Path, start: &str, end: &str, content: &str) {
    let text = std::fs::read_to_string(page).unwrap_or_else(|e| panic!("{}: {e}", page.display()));
    let newline = if text.contains("\r\n") { "\r\n" } else { "\n" };
    let a = text.find(start).unwrap_or_else(|| panic!("{} has no {start}", page.display())) + start.len();
    let b = a + text[a..].find(end).unwrap_or_else(|| panic!("{} has no {end}", page.display()));
    let content = content.trim().replace("\r\n", "\n").replace('\n', newline);
    let filled = format!("{}{newline}{content}{newline}{}", &text[..a], &text[b..]);
    std::fs::write(page, filled).unwrap();
}

/// The guide's pages in order, with their titles in the navigation line at
/// the top of each page
const PAGES: [(&str, &str); 16] = [
    ("README.md", "Guide"),
    ("walkthrough.md", "Walkthrough"),
    ("files.md", "Files"),
    ("database.md", "Database & enzyme"),
    ("modifications.md", "Modifications"),
    ("spectra.md", "Tolerances & spectra"),
    ("scoring.md", "Scoring & output"),
    ("crosslinking.md", "Crosslinking"),
    ("quantification.md", "Quantification"),
    ("design.md", "Design"),
    ("progress.md", "Progress"),
    ("annotated-spectra.md", "Annotated spectra"),
    ("raw-data-viewer.md", "Raw-data viewer"),
    ("explorer.md", "Results explorer"),
    ("features.md", "What XNova does"),
    ("benchmark.md", "Benchmarks"),
];

/// The navigation line of `page`: every page of the guide linked, `page`
/// itself in bold (between `<!-- nav -->` and `<!-- /nav -->`)
fn navigation(page: &str) -> String {
    PAGES
        .iter()
        .map(|(file, title)| if *file == page { format!("**{title}**") } else { format!("[{title}]({file})") })
        .collect::<Vec<_>>()
        .join(" · ")
}

/// The links at the end of `page`: the page before it, the guide's front
/// page and the page after it (between `<!-- pager -->` and `<!-- /pager -->`)
fn pager(page: &str) -> String {
    let at = PAGES.iter().position(|(file, _)| *file == page).expect("a page of the guide");
    let mut links = Vec::new();
    if at > 0 {
        let (file, title) = PAGES[at - 1];
        links.push(format!("← [{title}]({file})"));
    }
    if at > 1 {
        links.push("[Guide](README.md)".to_string());
    }
    if let Some((file, title)) = PAGES.get(at + 1) {
        links.push(format!("[{title}]({file}) →"));
    }
    links.join(" · ")
}

/// The navigation line at the top of every page of the guide, and the
/// previous / next links at its end
fn fill_navigation(docs: &Path) {
    for (file, _) in PAGES {
        fill_between(&docs.join(file), "<!-- nav -->", "<!-- /nav -->", &navigation(file));
        fill_between(&docs.join(file), "<!-- pager -->", "<!-- /pager -->", &pager(file));
    }
}

/// The repository's docs folder
fn repo_docs() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs")
}

/// Every page of the guide starts with its navigation line, with itself in
/// bold, and ends with the links to the pages before and after it
/// (`guide_navigation` rewrites them after a page is added)
#[test]
fn every_guide_page_has_its_navigation() {
    let docs = repo_docs();
    for (file, title) in PAGES {
        let text = std::fs::read_to_string(docs.join(file)).unwrap_or_else(|e| panic!("docs/{file}: {e}")).replace("\r\n", "\n");
        let block = format!("<!-- nav -->\n{}\n<!-- /nav -->", navigation(file));
        assert!(text.starts_with(&block), "docs/{file} does not start with its navigation line");
        assert!(navigation(file).contains(&format!("**{title}**")));
        let end = format!("<!-- pager -->\n{}\n<!-- /pager -->", pager(file));
        assert!(text.trim_end().ends_with(&end), "docs/{file} does not end with its previous / next links");
    }
    assert_eq!(pager("README.md"), "[Walkthrough](walkthrough.md) →");
    assert_eq!(pager("walkthrough.md"), "← [Guide](README.md) · [Files](files.md) →");
    assert_eq!(pager("files.md"), "← [Walkthrough](walkthrough.md) · [Guide](README.md) · [Database & enzyme](database.md) →");
    assert_eq!(pager("database.md"), "← [Files](files.md) · [Guide](README.md) · [Modifications](modifications.md) →");
    assert_eq!(pager("benchmark.md"), "← [What XNova does](features.md) · [Guide](README.md)");
    // and every page in docs/ is in the list
    let listed: Vec<&str> = PAGES.iter().map(|(file, _)| *file).collect();
    for entry in std::fs::read_dir(&docs).unwrap().filter_map(Result::ok) {
        let name = entry.file_name().to_string_lossy().into_owned();
        assert!(!name.ends_with(".md") || listed.contains(&name.as_str()), "docs/{name} is not in the guide's pages");
    }
}

/// Write the navigation line at the top of every page (after adding one to
/// `PAGES`): `cargo test -p sage-gui guide_navigation -- --ignored`
#[test]
#[ignore]
fn guide_navigation() {
    fill_navigation(&repo_docs());
}

fn example_dir() -> PathBuf {
    PathBuf::from(std::env::var("SAGE_GUI_EXAMPLE").expect("set SAGE_GUI_EXAMPLE"))
}

/// The example search's settings, as a user would set them in the window:
/// the defaults, with the ribosome library's FASTA and run and the paper's
/// settings (as in the benchmark): trypsin with 3 missed cleavages, peptides
/// of 6 to 50 residues, DSSO on lysines, 5 / 10 ppm and charges 2 to 6
fn example_settings(dir: &Path) -> Settings {
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    let json = serde_json::json!({
        "database": {
            "fasta": path("ribosome_171.fasta"),
            "enzyme": { "enzymes": ["trypsin"], "missed_cleavages": 3, "min_len": 6, "max_len": 50 },
            "static_mods": { "C": { "mass": 57.021464, "name": "UNIMOD:4" } },
            "variable_mods": { "M": [{ "mass": 15.994915, "max_count": 2, "name": "UNIMOD:35" }] }
        },
        "crosslink": { "reagent": "dsso", "residues": "K", "protein_nterm": false },
        "precursor_tol": { "ppm": [-5.0, 5.0] },
        "fragment_tol": { "ppm": [-10.0, 10.0] },
        "precursor_charge": [2, 6],
        "mzml_paths": [path("20210203_QExHFX3_RSLC10_DSSO_mainlib_rep1.raw")],
        "output_directory": path("results")
    });
    Settings::from_json(&json).expect("the example's settings")
}

/// The sage.exe of the XNova unzipped in the example folder
fn example_sage(dir: &Path) -> String {
    let unzipped = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(Result::ok)
        .map(|e| e.path())
        .find(|p| p.join("sage.exe").is_file())
        .expect("XNova unzipped in the example folder");
    unzipped.join("sage.exe").to_string_lossy().into_owned()
}

/// The window as the guide shows it: the example's settings, the dark theme,
/// and nothing of this computer's saved state (saved crosslinkers and
/// modifications, tools, limits)
fn example_app(ctx: &egui::Context, s: &Settings, sage: &str) -> SageGui {
    // the example's sage.exe is the one beside sage-gui, as in an unzipped XNova
    runner::TEST_BESIDE.with(|b| *b.borrow_mut() = Some(PathBuf::from(sage)));
    theme::install(ctx, true);
    let mut app = SageGui::new(ctx);
    app.s = s.clone();
    app.dark = true;
    theme::set_dark(ctx, true);
    app.sage_exe = sage.to_string();
    app.converter_exe = String::new();
    app.convert_raw = false;
    app.parquet = false;
    app.telemetry = false;
    app.threads = system::cpu_threads();
    app.max_ram_gb = 0.0;
    app.mimalloc = true;
    app.verbose_log = true;
    app.gpu_device = String::new();
    app.log_time = Default::default();
    app.library = library::Library::default();
    app.library_ed = Default::default();
    app.fit_step = FIT_STEPS;
    app.problems = app.sage_checks();
    app
}

/// A settings tab's whole height, drawn, with what it noted
#[derive(Default)]
struct Shot {
    app: Option<SageGui>,
    items: Vec<Item>,
    ready: bool,
}

/// Draw `tab` with `s` as the example's window would (dark), save it as
/// `images/<name>.png` (the tab's whole height) and return what it noted
fn tab_picture(images: &Path, name: &str, tab: Tab, s: &Settings, sage: &str, save: bool) -> Vec<Item> {
    let (settings, sage) = (s.clone(), sage.to_string());
    let mut lookup = unimod::Lookup::default();
    let mut harness = Harness::builder().with_size(egui::vec2(1000.0, 900.0)).with_pixels_per_point(1.25).build_ui_state(
        move |ui, shot: &mut Shot| {
            let Some(app) = shot.app.as_mut() else {
                shot.app = Some(example_app(ui.ctx(), &settings, &sage));
                return;
            };
            start_noting();
            ui.add_space(4.0);
            match tab {
                Tab::Files => app.files_tab(ui),
                Tab::Database => database_tab(ui, &mut app.s),
                Tab::Modifications => {
                    modifications_tab(ui, &mut app.s, &mut lookup, &mut app.library, &mut app.library_ed)
                }
                Tab::Spectra => spectra_tab(ui, &mut app.s),
                Tab::Scoring => scoring_tab(ui, &mut app.s),
                Tab::Crosslink => crosslink_tab(ui, &mut app.s, &mut app.library, &mut app.library_ed),
                Tab::Quant => {
                    quant_tab(ui, &mut app.s);
                }
                Tab::Design => design_ui::design_tab(ui, &mut app.s, &mut app.design_ui),
                _ => unreachable!("settings tabs only"),
            }
            shot.items = stop_noting();
            // the Files tab says whether sage.exe can use the GPU: wait for its answer
            shot.ready = tab != Tab::Files || app.gpu_support.is_some();
        },
        Shot::default(),
    );
    harness.run_steps(3);
    let t = std::time::Instant::now();
    while !harness.state().ready && t.elapsed().as_secs() < 60 {
        harness.step();
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    harness.fit_contents();
    harness.run_steps(2);
    if save {
        let path = images.join(format!("{name}.png"));
        harness.render().expect("render").save(&path).unwrap();
        println!("{}", path.display());
    }
    harness.state().items.clone()
}

/// The Design tab's pictures: 16 runs of three conditions on two days, two
/// library runs identified only and a QC run excluded, the KO-A runs
/// selected with their condition token picked (tab-design); and three
/// TMTpro-16 plexes of four fractions each, laid out by the planner with a
/// bridge in 134N (tab-design-isobaric); two TMT10 plexes hyperplexed
/// with SILAC, a sample per label (tab-design-hyperplex); and SILAC
/// mixtures, two of them label-swapped (tab-design-labels)
fn design_pictures(images: &Path, s: &Settings, sage: &str) {
    let dir = Path::new(&s.output_directory).parent().map(Path::to_path_buf).unwrap_or_default();
    let mut runs = Vec::new();
    let mut id = 4584409;
    for day in ["20261212", "20261213"] {
        for condition in ["Control", "KO-A", "WT"] {
            for _ in 0..(if day == "20261212" { 3 } else { 2 }) {
                runs.push((format!("{day}_timsTOF_{condition}_{id}.d"), condition));
                id += 1;
            }
        }
    }
    let mut lfq = s.clone();
    lfq.crosslink.enabled = false;
    lfq.lfq = true;
    lfq.spectra = runs.iter().map(|(r, _)| dir.join("timsTOF").join(r).to_string_lossy().into_owned()).collect();
    for extra in ["20261212_timsTOF_Library-GPF1_4584399.d", "20261212_timsTOF_Library-GPF2_4584400.d", "20261213_timsTOF_QC-HeLa_4584425.d"] {
        lfq.spectra.push(dir.join("timsTOF").join(extra).to_string_lossy().into_owned());
    }
    for condition in ["Control", "KO-A", "WT"] {
        let files: Vec<String> = runs.iter().filter(|(_, c)| *c == condition).map(|(r, _)| r.clone()).collect();
        lfq.design.set_condition(&files, condition);
    }
    for (r, _) in &runs {
        lfq.design.row_mut(r).batch = r[..8].to_string();
    }
    // the last WT sample injected twice
    let last_wt: Vec<String> = runs.iter().filter(|(_, c)| *c == "WT").map(|(r, _)| r.clone()).rev().take(2).collect();
    lfq.design.injections(&[last_wt[1].clone(), last_wt[0].clone()]);
    lfq.design.row_mut("20261212_timsTOF_Library-GPF1_4584399.d").run_type = design::RunType::Identify;
    lfq.design.row_mut("20261212_timsTOF_Library-GPF2_4584400.d").run_type = design::RunType::Identify;
    lfq.design.row_mut("20261213_timsTOF_QC-HeLa_4584425.d").run_type = design::RunType::Exclude;
    let ko: Vec<String> = runs.iter().filter(|(_, c)| *c == "KO-A").map(|(r, _)| r.clone()).collect();
    design_picture(images, "tab-design", &lfq, sage, design_ui::DesignUi::demo(&ko, vec![2], "_ ", &[]));

    let mut tmt = s.clone();
    tmt.crosslink.enabled = false;
    tmt.tmt = Tmt::Tmt16;
    tmt.tmt_level = sage_core::tmt::QuantLevel::Ms2;
    tmt.iso.reference = sage_core::tmt_integrator::Reference::Sample;
    tmt.spectra.clear();
    for plex in 1..=3 {
        for fraction in 1..=4 {
            let name = format!("20261212_Exploris_TMTpro_P{plex}_F{fraction:02}.raw");
            tmt.spectra.push(dir.join("tmt").join(&name).to_string_lossy().into_owned());
            let r = tmt.design.row_mut(&name);
            r.plex = format!("P{plex}");
            r.fraction = Some(fraction);
        }
    }
    let channels = tmt.tmt.channels(&[]);
    let plan = design::plan_layout(&design::PlanInput {
        conditions: vec![("Ctrl".into(), 15), ("KO".into(), 15), ("Drug".into(), 12)],
        channels: channels.clone(),
        bridge: Some(channels.len() - 1),
        reserved: Default::default(),
        prefix: "P".into(),
    })
    .expect("a layout");
    tmt.iso.plexes = plan;
    let selected: Vec<String> = tmt.spectra.iter().take(4).map(|p| design::file_name(p).to_string()).collect();
    let cells: Vec<(usize, usize)> = (0..3).map(|k| (k, channels.len() - 1)).collect();
    design_picture(images, "tab-design-isobaric", &tmt, sage, design_ui::DesignUi::demo(&selected, vec![3], "_ ", &cells));

    // hyperplexing: TMT10 on SILAC duplex, a sample per label: the light
    // channels untreated, the heavy ones treated, each with its bridge
    let mut hyper = s.clone();
    hyper.crosslink.enabled = false;
    hyper.tmt = Tmt::Tmt10;
    hyper.tmt_level = sage_core::tmt::QuantLevel::Ms2;
    hyper.iso.reference = sage_core::tmt_integrator::Reference::Sample;
    hyper.labels.enabled = true;
    hyper.labels.set(crate::settings::LabelPreset::SilacDuplex);
    hyper.spectra.clear();
    for plex in 1..=2 {
        for fraction in 1..=4 {
            let name = format!("20261212_QE-HF_TMT10-SILAC_P{plex}_F{fraction:02}.raw");
            hyper.spectra.push(dir.join("tmt").join(&name).to_string_lossy().into_owned());
            let r = hyper.design.row_mut(&name);
            r.plex = format!("P{plex}");
            r.fraction = Some(fraction);
        }
    }
    let channels = hyper.tmt.channels(&[]);
    hyper.iso.plexes = design::plan_layout(&design::PlanInput {
        conditions: vec![("WT".into(), 8), ("KO".into(), 8)],
        channels: channels.clone(),
        bridge: Some(channels.len() - 1),
        reserved: Default::default(),
        prefix: "P".into(),
    })
    .expect("a layout");
    let plexes = ["P1".to_string(), "P2".to_string()];
    let labels = ["light".to_string(), "heavy".to_string()];
    hyper.iso.split_lanes(&plexes, &labels, &channels);
    for plex in &plexes {
        for (label, treated) in [("light", ""), ("heavy", "+drug")] {
            let mut rows = hyper.iso.lane_of(plex, Some(label), &channels);
            for a in rows.iter_mut().filter(|a| !a.condition.is_empty()) {
                let condition = format!("{}{treated}", a.condition.trim_end_matches(&format!("_{label}")));
                a.sample = format!("{condition}_{}", a.replicate);
                a.condition = condition;
            }
            hyper.iso.set_lane(plex, Some(label), rows);
        }
    }
    let selected: Vec<String> = Vec::new();
    let cells: Vec<(usize, usize)> = (0..4).map(|k| (k, channels.len() - 1)).collect();
    design_picture(images, "tab-design-hyperplex", &hyper, sage, design_ui::DesignUi::demo(&selected, vec![3], "_ ", &cells));

    // label swaps: SILAC mixtures, Control light and Treated heavy in the
    // forward ones, the other way round in the reverse ones
    let mut silac = s.clone();
    silac.crosslink.enabled = false;
    silac.labels.enabled = true;
    silac.labels.set(crate::settings::LabelPreset::SilacDuplex);
    silac.spectra.clear();
    let mut reverse = Vec::new();
    for (mixture, light, heavy) in [("Fwd", "Control", "Treated"), ("Rev", "Treated", "Control")] {
        for rep in 1..=2 {
            let names: Vec<String> = (1..=2).map(|f| format!("20261212_Exploris_SILAC_{mixture}{rep}_F{f:02}.raw")).collect();
            for name in &names {
                silac.spectra.push(dir.join("silac").join(name).to_string_lossy().into_owned());
            }
            silac.design.set_condition(&names, mixture);
            for (f, name) in names.iter().enumerate() {
                let r = silac.design.row_mut(name);
                r.bio_rep = Some(rep);
                r.fraction = Some(f as u32 + 1);
            }
            let labels: std::collections::BTreeMap<String, String> =
                [("light".to_string(), light.to_string()), ("heavy".to_string(), heavy.to_string())].into();
            silac.design.set_labels(&names, &labels);
            if mixture == "Rev" {
                reverse.extend(names);
            }
        }
    }
    silac.reference_condition = "Control".into();
    let st = design_ui::DesignUi::demo(&reverse, vec![3], "_ ", &[]).with_label_text(&["Treated", "Control"]);
    design_picture(images, "tab-design-labels", &silac, sage, st);
}

/// The Design tab drawn with `st` as its state, saved as `images/<name>.png`
fn design_picture(images: &Path, name: &str, s: &Settings, sage: &str, st: design_ui::DesignUi) {
    let (settings, sage) = (s.clone(), sage.to_string());
    let mut state = Some(st);
    let mut harness = Harness::builder().with_size(egui::vec2(1100.0, 900.0)).with_pixels_per_point(1.25).build_ui_state(
        move |ui, shot: &mut Shot| {
            let Some(app) = shot.app.as_mut() else {
                let mut app = example_app(ui.ctx(), &settings, &sage);
                if let Some(st) = state.take() {
                    app.design_ui = st;
                }
                shot.app = Some(app);
                return;
            };
            ui.add_space(4.0);
            design_ui::design_tab(ui, &mut app.s, &mut app.design_ui);
            shot.ready = true;
        },
        Shot::default(),
    );
    harness.run_steps(4);
    harness.fit_contents();
    harness.run_steps(2);
    let path = images.join(format!("{name}.png"));
    harness.render().expect("render").save(&path).unwrap();
    println!("{}", path.display());
}

/// The Design tab's pictures alone (`SAGE_GUI_GUIDE`, `SAGE_GUI_EXAMPLE`)
#[test]
#[ignore]
fn guide_design_pictures() {
    let docs = PathBuf::from(std::env::var("SAGE_GUI_GUIDE").expect("set SAGE_GUI_GUIDE"));
    let images = docs.join("images");
    std::fs::create_dir_all(&images).unwrap();
    let dir = example_dir();
    design_pictures(&images, &example_settings(&dir), &example_sage(&dir));
}

/// The whole window (dark) on `tab`, `size` points, saved as `images/<name>.png`
fn window_picture(images: &Path, name: &str, tab: Tab, size: egui::Vec2, s: &Settings, sage: &str) {
    let (settings, sage, folder) = (s.clone(), sage.to_string(), s.output_directory.clone());
    let mut app: Option<SageGui> = None;
    let mut harness = Harness::builder().with_size(size).with_pixels_per_point(1.25).build_state(
        move |ctx, ready: &mut bool| {
            let Some(app) = app.as_mut() else {
                let mut new = example_app(ctx, &settings, &sage);
                new.tab = tab;
                if tab == Tab::Viewer {
                    new.viewer.open_and_pick(&folder);
                }
                app = Some(new);
                return;
            };
            app.draw(ctx);
            // the Files tab says whether sage.exe can use the GPU: wait for its answer
            *ready = (tab != Tab::Viewer || app.viewer.pick_annotated()) && (tab != Tab::Files || app.gpu_support.is_some());
        },
        false,
    );
    harness.run_steps(3);
    let t = std::time::Instant::now();
    while !*harness.state() && t.elapsed().as_secs() < 90 {
        harness.step();
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    harness.run_steps(4);
    let path = images.join(format!("{name}.png"));
    harness.render().expect("render").save(&path).unwrap();
    println!("{}", path.display());
}

/// The FASTA fields' Download window over the Files tab (UniProt's
/// proteomes now, else the cached ones), saved as `images/fasta-download.png`
fn download_picture(images: &Path, s: &Settings, sage: &str) {
    let (settings, sage) = (s.clone(), sage.to_string());
    let catalog = databases::picture_catalog();
    let folder = databases::default_folder(&sage).display().to_string();
    let mut app: Option<SageGui> = None;
    let mut harness = Harness::builder().with_size(egui::vec2(1100.0, 860.0)).with_pixels_per_point(1.25).build_state(
        move |ctx, _: &mut bool| {
            let Some(app) = app.as_mut() else {
                let mut new = example_app(ctx, &settings, &sage);
                new.tab = Tab::Files;
                let upid = catalog.proteomes.first().map(|p| p.upid.clone()).unwrap_or_default();
                new.fasta_download.open_with(databases::Target::Fasta, &folder, catalog.clone());
                let options = databases::Options { reviewed: true, isoforms: false, trembl: false, irt: false, contaminants: true };
                new.fasta_download.preview(&upid, options, false, false);
                app = Some(new);
                return;
            };
            app.draw(ctx);
        },
        false,
    );
    harness.run_steps(8);
    let path = images.join("fasta-download.png");
    harness.render().expect("render").save(&path).unwrap();
    println!("{}", path.display());
}

/// The Download window's picture alone (`guide_pictures` makes it with the others)
#[test]
#[ignore]
fn guide_download_picture() {
    let docs = PathBuf::from(std::env::var("SAGE_GUI_GUIDE").expect("set SAGE_GUI_GUIDE"));
    let dir = example_dir();
    download_picture(&docs.join("images"), &example_settings(&dir), &example_sage(&dir));
}

#[test]
fn tables_merge_what_each_drawing_showed() {
    let row = |l: &str| Item::Row { label: l.into(), tip: format!("tip {l}") };
    let mut sections = Sections::new();
    merge(&mut sections, &[Item::Heading("A".into()), row("a1"), row("a3"), Item::Heading("C".into()), row("c1")]);
    // a second drawing shows a row and a section the first did not
    merge(&mut sections, &[Item::Heading("A".into()), row("a1"), row("a2"), row("a3"), Item::Heading("B".into()), row("b1")]);
    let order: Vec<(String, Vec<String>)> =
        sections.iter().map(|(s, rows)| (s.clone(), rows.iter().map(|(l, _)| l.clone()).collect())).collect();
    assert_eq!(
        order,
        [
            ("A".to_string(), vec!["a1".to_string(), "a2".to_string(), "a3".to_string()]),
            ("B".to_string(), vec!["b1".to_string()]),
            ("C".to_string(), vec!["c1".to_string()]),
        ]
    );
    let text = tables(&sections);
    assert!(text.contains("#### A\n\n| Option | What it does |\n|---|---|\n| **a1** | tip a1 |"), "{text}");
    assert_eq!(cell("one | two\n  three  "), "one \\| two<br>three");
}

/// Step 1: the example search's configuration, as Run search writes it
#[test]
#[ignore]
fn guide_example_config() {
    let dir = example_dir();
    let s = example_settings(&dir);
    let path = dir.join("sage_search.json");
    std::fs::write(&path, serde_json::to_string_pretty(&s.to_json(&s.spectra)).unwrap()).unwrap();
    println!("{}", path.display());
}

/// Step 3: the pictures and the option tables
#[test]
#[ignore]
fn guide_pictures() {
    let docs = PathBuf::from(std::env::var("SAGE_GUI_GUIDE").expect("set SAGE_GUI_GUIDE"));
    let images = docs.join("images");
    std::fs::create_dir_all(&images).unwrap();
    let dir = example_dir();
    let s = example_settings(&dir);
    let sage = example_sage(&dir);

    // the settings tabs: a picture of the example's, and every option shown
    // with other settings too (a linear search with TMT and LFQ, a
    // non-cleavable multivalent crosslinker, two databases, disulfides;
    // on the Quantification tab also SILAC and dimethyl labels)
    let mut linear = s.clone();
    linear.crosslink.enabled = false;
    linear.tmt = Tmt::Tmt16;
    linear.lfq = true;
    let mut other = s.clone();
    other.crosslink.reagent = Reagent::Bs3;
    other.crosslink.multivalent = true;
    other.crosslink.valency = 3;
    other.database_1 = dir.join("complex1.fasta").to_string_lossy().into_owned();
    other.database_2 = dir.join("complex2.fasta").to_string_lossy().into_owned();
    let mut disulfide = s.clone();
    disulfide.crosslink.reagent = Reagent::Disulfide;
    disulfide.crosslink.cysteine_sites();
    disulfide.crosslink.disulfide_etd = true;
    // labeling: SILAC triplex on the crosslink search (the third picture, with
    // its Mixed crosslinks row), dimethyl on a linear search
    let mut silac = s.clone();
    silac.labels.enabled = true;
    silac.labels.set(settings::LabelPreset::SilacTriplex);
    let mut dimethyl = linear.clone();
    dimethyl.tmt = Tmt::None;
    dimethyl.lfq = false;
    dimethyl.labels.enabled = true;
    dimethyl.labels.set(settings::LabelPreset::DimethylTriplex);
    // the Quantification tab's picture: the example with label-free
    // quantification on (the example search itself quantifies nothing)
    let mut with_lfq = s.clone();
    with_lfq.lfq = true;
    // and with XNova 2.5's tracing, whose rows only it shows
    let mut xnova25 = with_lfq.clone();
    xnova25.ms1.detection = sage_core::ms1quant::PeakDetection::Xnova25;
    // isobaric labels: TMT-16 on a linear search (the second picture);
    // TMT-35 with a reference sample on the crosslink search (its tags and the
    // crosslink levels); custom reporter masses (their row)
    let mut tmt = s.clone();
    tmt.crosslink.enabled = false;
    tmt.tmt = Tmt::Tmt16;
    tmt.tmt_level = sage_core::tmt::QuantLevel::Ms2;
    let mut tmt_xl = s.clone();
    tmt_xl.tmt = Tmt::Tmt35;
    tmt_xl.iso.reference = sage_core::tmt_integrator::Reference::Sample;
    let mut tmt_custom = tmt.clone();
    tmt_custom.tmt = Tmt::Custom;
    tmt_custom.iso.reporter_mz = vec![126.127726, 127.124761];
    let pages = [
        (Tab::Files, "files"),
        (Tab::Database, "database"),
        (Tab::Modifications, "modifications"),
        (Tab::Spectra, "spectra"),
        (Tab::Scoring, "scoring"),
        (Tab::Crosslink, "crosslinking"),
        (Tab::Quant, "quantification"),
    ];
    for (tab, key) in pages {
        let mut sections = Sections::new();
        let shown = if tab == Tab::Quant { &with_lfq } else { &s };
        merge(&mut sections, &tab_picture(&images, &format!("tab-{key}"), tab, shown, &sage, true));
        if tab == Tab::Quant {
            merge(&mut sections, &tab_picture(&images, "tab-quantification-isobaric", tab, &tmt, &sage, true));
            merge(&mut sections, &tab_picture(&images, "tab-quantification-labeling", tab, &silac, &sage, true));
        }
        let mut variants = vec![&linear, &other, &disulfide];
        if tab == Tab::Quant {
            variants.extend([&dimethyl, &xnova25, &tmt_xl, &tmt_custom]);
        }
        for variant in variants {
            merge(&mut sections, &tab_picture(&images, "", tab, variant, &sage, false));
        }
        fill(&docs.join(format!("{key}.md")), key, &tables(&sections));
    }

    // the Design tab: runs named as a timsTOF lab names them, and TMTpro plexes
    design_pictures(&images, &s, &sage);

    // the whole window, and the example's results on the Annotated spectra tab
    window_picture(&images, "window", Tab::Files, egui::vec2(1100.0, 760.0), &s, &sage);
    window_picture(&images, "tab-annotated-spectra", Tab::Viewer, egui::vec2(1300.0, 900.0), &s, &sage);
    // the FASTA fields' Download window
    download_picture(&images, &s, &sage);
    fill_navigation(&docs);
}

/// Step 4: the raw-data viewer on the example's results, served for a
/// browser to take its pictures. Prints the address of the run with its
/// identifications (`RAWVIEW_RUN`) and of the crosslink the Annotated spectra
/// picture shows (`RAWVIEW_MATCH`), both dark, then serves for
/// `SAGE_GUI_SERVE_SECONDS` (300 by default)
#[test]
#[ignore]
fn guide_rawview_server() {
    let folder = example_settings(&example_dir()).output_directory;
    let mut viewer = viewer::Viewer::default();
    viewer.open_and_pick(&folder);
    let (file, scan, crosslinks, _) = viewer.picked().expect("a crosslink to show");
    let server = rawview::server::Server::start().unwrap();
    let id = server.open_results(Path::new(&folder)).unwrap();
    let run = [("theme", "dark".to_string()), ("results", id.to_string())];
    println!("RAWVIEW_RUN {}", server.url(&run));
    let (table, row) = server.find_row(id, &file, &scan, crosslinks).expect("the match in a result table");
    let mut at_match = run.to_vec();
    at_match.push(("table", table));
    at_match.push(("row", row.to_string()));
    println!("RAWVIEW_MATCH {}", server.url(&at_match));
    let seconds = std::env::var("SAGE_GUI_SERVE_SECONDS").ok().and_then(|s| s.parse().ok()).unwrap_or(300);
    std::thread::sleep(std::time::Duration::from_secs(seconds));
}
