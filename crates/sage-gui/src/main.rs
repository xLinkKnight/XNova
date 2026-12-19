//! `sage-gui`: a desktop window for editing Sage search settings, choosing
//! input files and running `sage.exe`. Every field explains itself on hover.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod clock;
mod databases;
mod design;
mod design_ui;
mod display;
#[cfg(test)]
mod guide;
mod isobaric;
mod isobaric_ui;
mod library;
mod logview;
mod progress;
mod rawview;
mod runner;
mod settings;
mod system;
mod usage;
mod theme;
mod unimod;
mod update;
mod viewer;
mod xiview;

use eframe::egui::{self, Color32, ComboBox, Response, RichText, TextEdit, Ui};
use runner::{Job, Status, Step};
use settings::{
    Backend, Integration, ModKind, Modification, PeakScoring, PrecursorSource, Reagent, Settings, TolUnit,
    Tolerance, Tmt,
};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

/// Start-up frames used to measure the tabs: two per tab
const FIT_STEPS: usize = 2 * Tab::ALL.len();

/// The project on GitHub (the link next to the light/dark switch)
const REPO_URL: &str = "https://github.com/xLinkKnight/XNova";

fn main() -> eframe::Result {
    // a window that closes unexpectedly says why (and %APPDATA%\sage-gui\crash.log keeps it)
    display::record_panics();
    let mut options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("XNova")
            // the XNova icon (from the XNova logo design files)
            .with_icon(
                eframe::icon_data::from_png_bytes(include_bytes!("../assets/xnova.png"))
                    .expect("the bundled icon is a valid PNG"),
            )
            .with_inner_size([1040.0, 780.0])
            .with_min_inner_size([720.0, 480.0]),
        ..Default::default()
    };
    // Direct3D 12 (works over Remote Desktop), unless XNOVA_RENDERER says otherwise
    let renderer = display::Renderer::chosen();
    renderer.apply(&mut options);
    // `sage-gui --view <results folder>` opens the annotated spectra of a search,
    // `sage-gui --xiview <results folder>` its crosslinks in xiVIEW (web browser),
    // `sage-gui --circos <results folder> [style.json | template]` writes its
    // crosslink plot (no window), in the style of the file or saved template
    // given, else of the default template;
    // `sage-gui --network <results folder> [style.json] [--look-up]` its
    // protein network, with what was looked up about its proteins (looked up
    // in UniProt and STRING first with --look-up)
    if std::env::args().nth(1).as_deref() == Some("--network") {
        let args: Vec<String> = std::env::args().skip(2).collect();
        let look_up = args.iter().any(|a| a == "--look-up");
        let mut rest = args.iter().filter(|a| *a != "--look-up");
        let folder = rest.next().cloned().unwrap_or_else(|| ".".into());
        let style = match rest.next() {
            Some(path) => match std::fs::read_to_string(path).map_err(|e| e.to_string()).and_then(|t| viewer::network::NetworkStyle::from_json(&t)) {
                Ok(style) => style,
                Err(e) => {
                    eprintln!("{path}: {e}");
                    std::process::exit(1);
                }
            },
            None => viewer::network::NetworkStyle::default(),
        };
        match viewer::network::write_figures(Path::new(&folder), &style, look_up) {
            Ok((files, problems)) => {
                for p in problems {
                    eprintln!("{p}");
                }
                if files.is_empty() {
                    eprintln!("{folder}: no crosslinked proteins");
                }
                for f in files {
                    println!("{}", f.display());
                }
                return Ok(());
            }
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(1);
            }
        }
    }
    // the target-decoy figures of a crosslink results folder, into its fdr folder
    if std::env::args().nth(1).as_deref() == Some("--fdr") {
        let folder = std::env::args().nth(2).unwrap_or_else(|| ".".into());
        match viewer::fdr::write_figures(Path::new(&folder)) {
            Ok((files, note)) => {
                for f in files {
                    println!("{}", f.display());
                }
                match note {
                    Some(note) => println!("{note}"),
                    None => eprintln!("{folder}: no crosslink matches (crosslinks.sage.tsv)"),
                }
                return Ok(());
            }
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(1);
            }
        }
    }
    if std::env::args().nth(1).as_deref() == Some("--circos") {
        let folder = std::env::args().nth(2).unwrap_or_else(|| ".".into());
        let library = library::Library::load();
        if let Some(e) = &library.error {
            eprintln!("{e}");
        }
        let style = match std::env::args().nth(3) {
            Some(path) if Path::new(&path).is_file() => {
                match std::fs::read_to_string(&path).map_err(|e| e.to_string()).and_then(|t| viewer::circos::CircosStyle::from_json(&t)) {
                    Ok(style) => style,
                    Err(e) => {
                        eprintln!("{path}: {e}");
                        std::process::exit(1);
                    }
                }
            }
            Some(name) => match library.template(&name) {
                Some((_, t)) => t.apply(&viewer::circos::CircosStyle::default()),
                None => {
                    let names: Vec<&str> = library.circos_templates.iter().map(|t| t.name.as_str()).collect();
                    eprintln!(
                        "{name}: neither a style file nor a saved template{}",
                        if names.is_empty() { " (none saved yet)".to_string() } else { format!(" ({})", names.join(", ")) }
                    );
                    std::process::exit(1);
                }
            },
            None => library.circos_style(),
        };
        match viewer::circos::write_figures(Path::new(&folder), &style) {
            Ok((files, summary)) => {
                for f in files {
                    println!("{}", f.display());
                }
                if let Some(summary) = summary {
                    println!("crosslink plot: {summary}");
                }
                return Ok(());
            }
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(1);
            }
        }
    }
    let mut args = std::env::args().skip(1);
    let (view, xiview) = match args.next().as_deref() {
        Some("--view") => (args.next(), None),
        Some("--xiview") => (None, args.next()),
        _ => (None, None),
    };
    let result = eframe::run_native(
        "XNova",
        options,
        Box::new(move |cc| {
            let mut app = SageGui::new(&cc.egui_ctx);
            if let Some(folder) = view {
                app.view_spectra(Path::new(&folder));
            }
            if let Some(folder) = xiview {
                app.open_xiview(Path::new(&folder));
            }
            Ok(Box::new(app))
        }),
    );
    // the window did not open: XNova again with the next renderer, or why not
    if let Err(e) = &result {
        if display::window_failed(renderer, &e.to_string()) {
            return Ok(());
        }
    }
    result
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tab {
    Files,
    Database,
    Modifications,
    Spectra,
    Scoring,
    Crosslink,
    /// Label-free, SILAC / dimethyl and TMT quantification
    Quant,
    /// The experiment design: conditions, replicates, plexes' channels
    Design,
    /// Shown once a search has been started
    Progress,
    /// Annotated spectra of the results
    Viewer,
}

impl Tab {
    const ALL: [(Tab, &'static str); 10] = [
        (Tab::Files, "Files"),
        (Tab::Database, "Database & enzyme"),
        (Tab::Modifications, "Modifications"),
        (Tab::Spectra, "Tolerances & spectra"),
        (Tab::Scoring, "Scoring & output"),
        (Tab::Crosslink, "Crosslinking"),
        (Tab::Quant, "Quantification"),
        (Tab::Design, "Design"),
        (Tab::Progress, "Progress"),
        (Tab::Viewer, "Annotated spectra"),
    ];
}

struct SageGui {
    s: Settings,
    tab: Tab,
    sage_exe: String,
    converter_exe: String,
    /// Convert Thermo .raw files to mzML before the search, instead of
    /// letting sage.exe read them directly
    convert_raw: bool,
    parquet: bool,
    /// Send Sage's developers an anonymous usage report after each search
    /// (`--send-usage-statistics`): off unless ticked
    telemetry: bool,
    job: Option<Job>,
    /// Errors and warnings from the last check, shown above the log
    problems: Vec<(bool, String)>,
    show_json: bool,
    last_saved: Option<PathBuf>,
    unimod: unimod::Lookup,
    /// Crosslinkers and modifications saved under a name, kept on this computer
    library: library::Library,
    library_ed: library::Editor,
    /// The Design tab's selection, filters, undo history and planner
    design_ui: design_ui::DesignUi,
    /// Steps, metrics and errors of the current or last search
    tracker: Option<progress::Tracker>,
    /// The mobiligrams of the last search, being written in the background
    /// (files written, warnings, notes for the log)
    figures: Option<std::sync::mpsc::Receiver<(Vec<PathBuf>, Vec<String>, Vec<String>)>>,
    /// CPU / RAM / GPU / vRAM utilisation, shown on the Progress tab
    usage: usage::Monitor,
    dark: bool,
    /// Start-up frames spent measuring the tabs, see `measure_step`
    fit_step: usize,
    /// Largest width and height (points) by which a tab overflowed the scroll area
    overflow: egui::Vec2,
    /// CPU threads sage.exe may use (`--threads`)
    threads: usize,
    /// RAM cap for sage.exe in GB, 0 = no cap
    max_ram_gb: f64,
    /// sage.exe's memory allocator (`--allocator`): mimalloc, else the system's
    mimalloc: bool,
    /// sage.exe's detail messages in the log too (`SAGE_LOG`)
    verbose_log: bool,
    /// The GPU of non-cleavable crosslink searches (`--gpu`): a name as
    /// `sage.exe --gpu-info` lists it, `#n` for one of identical cards, or
    /// empty for the driver's choice
    gpu_device: String,
    /// What stands before each log line
    log_time: logview::TimeShown,
    /// The running search, watched for the log's notes
    watch: Watch,
    gpus: Vec<system::Gpu>,
    gpu_support: Option<system::GpuSupport>,
    gpu_probe: Option<std::sync::mpsc::Receiver<system::GpuSupport>>,
    /// `sage.exe --estimate` running in the background, and its last answer
    estimate: Option<std::sync::mpsc::Receiver<Result<String, String>>>,
    estimate_text: Option<Result<String, String>>,
    /// sage.exe path the GPU support was checked for
    probed_sage: String,
    /// sage.exe path whose version was asked, and its answer
    sage_version: (String, Option<String>),
    /// The "Annotated spectra" tab
    viewer: viewer::Viewer,
    /// The local xiVIEW server, started on first use
    xiview: Option<std::sync::Arc<xiview::server::Server>>,
    /// XNova's FDR at which xiVIEW gets the crosslinks (both q-values)
    xiview_fdr: xiview::data::Fdr,
    /// A results folder being loaded for xiVIEW
    xiview_loading: Option<std::sync::mpsc::Receiver<Result<String, String>>>,
    /// The last xiVIEW message: (error?, text)
    xiview_message: Option<(bool, String)>,
    /// The last xiVIEW page opened, to open again
    xiview_page: Option<String>,
    /// The raw-data viewer's local server, started on first use
    rawview: Option<std::sync::Arc<rawview::server::Server>>,
    /// A results folder being read for the raw-data viewer: its page's address
    rawview_loading: Option<std::sync::mpsc::Receiver<Result<String, String>>>,
    /// The last raw-data viewer message: (error?, text), and its page
    rawview_message: Option<(bool, String)>,
    rawview_page: Option<String>,
    /// A results folder's explorer being written by sage.exe (`--explorer`): its page
    explorer_loading: Option<std::sync::mpsc::Receiver<Result<PathBuf, String>>>,
    /// The last results-explorer message: (error?, text)
    explorer_message: Option<(bool, String)>,
    /// Whether to look for a new XNova version, and what was found (update.rs)
    updates: update::Updates,
    /// The FASTA fields' Download window: UniProt proteomes (databases.rs)
    fasta_download: databases::DownloadWindow,
}

/// Where the GUI remembers its last settings and tool paths between runs
fn state_path() -> Option<PathBuf> {
    let base = std::env::var_os("APPDATA").or_else(|| std::env::var_os("HOME"))?;
    Some(PathBuf::from(base).join("sage-gui").join("state.json"))
}

/// The GPU menu's first entry: no `--gpu`
const AUTO_GPU: &str = "Automatic (the graphics driver's fastest)";

/// The GPUs to choose from, as `(--gpu value, label)`: each hardware adapter
/// `sage.exe --gpu-info` lists (`name | backend | type`), by its name, or by
/// `#n` (its place in the list) when identical cards share the name
fn gpu_choices(adapters: &[String]) -> Vec<(String, String)> {
    let name = |a: &String| a.split(" | ").next().unwrap_or(a).to_string();
    let hardware: Vec<(usize, String)> =
        adapters.iter().enumerate().filter(|(_, a)| !a.ends_with("| Cpu")).map(|(i, a)| (i, name(a))).collect();
    hardware
        .iter()
        .map(|(i, n)| {
            if hardware.iter().filter(|(_, m)| m == n).count() > 1 {
                (format!("#{}", i + 1), format!("{n} (#{})", i + 1))
            } else {
                (n.clone(), n.clone())
            }
        })
        .collect()
}

/// Log detail from the saved state: verbose unless chosen otherwise. v1.9.4
/// saved "log_detail" whether it was chosen or not, so its "normal" is not
/// read as a choice.
fn verbose_log(state: &serde_json::Value) -> bool {
    state.get("log_level").and_then(|v| v.as_str()) != Some("normal")
}

/// The usage report for Sage's developers, from the saved state: off unless
/// ticked. Up to 2.5.0 it was on by default and saved as "telemetry" whether
/// chosen or not, so that key is not read: it starts unticked for everyone.
fn usage_statistics(state: &serde_json::Value) -> bool {
    state.get("usage_statistics").and_then(|v| v.as_bool()).unwrap_or(false)
}

#[cfg(test)]
mod state_test {
    use super::{usage_statistics, verbose_log};
    use serde_json::json;

    #[test]
    fn gpus_are_offered_by_name_or_number() {
        let listed: Vec<String> = [
            "NVIDIA T400 | Dx12 | DiscreteGpu",
            "NVIDIA RTX 5000 Ada Generation | Dx12 | DiscreteGpu",
            "Microsoft Basic Render Driver | Dx12 | Cpu",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        let choices = super::gpu_choices(&listed);
        assert_eq!(
            choices,
            [
                ("NVIDIA T400".to_string(), "NVIDIA T400".to_string()),
                ("NVIDIA RTX 5000 Ada Generation".to_string(), "NVIDIA RTX 5000 Ada Generation".to_string()),
            ],
            "the software adapter is not offered"
        );
        // two identical cards: by their place in --gpu-info's list
        let twins: Vec<String> = vec!["NVIDIA RTX A4000 | Dx12 | DiscreteGpu".into(), "NVIDIA RTX A4000 | Dx12 | DiscreteGpu".into()];
        let values: Vec<String> = super::gpu_choices(&twins).into_iter().map(|(v, _)| v).collect();
        assert_eq!(values, ["#1", "#2"]);
    }

    #[test]
    fn the_log_is_verbose_unless_normal_was_chosen() {
        assert!(verbose_log(&json!({})));
        assert!(verbose_log(&json!({"log_detail": "normal"})), "v1.9.4's saved default");
        assert!(verbose_log(&json!({"log_level": "verbose"})));
        assert!(!verbose_log(&json!({"log_level": "normal"})));
    }

    #[test]
    fn usage_statistics_are_off_unless_ticked() {
        assert!(!usage_statistics(&json!({})), "off by default");
        assert!(!usage_statistics(&json!({"telemetry": true})), "2.5.0's saved default is not carried over");
        assert!(usage_statistics(&json!({"usage_statistics": true})));
        assert!(!usage_statistics(&json!({"usage_statistics": false})));
    }
}

impl SageGui {
    fn new(ctx: &egui::Context) -> Self {
        let mut app = SageGui {
            s: Settings::default(),
            tab: Tab::Files,
            sage_exe: String::new(),
            converter_exe: String::new(),
            convert_raw: false,
            parquet: false,
            telemetry: false,
            job: None,
            problems: Vec::new(),
            show_json: false,
            last_saved: None,
            unimod: Default::default(),
            library: library::Library::load(),
            library_ed: Default::default(),
            design_ui: Default::default(),
            tracker: None,
            figures: None,
            usage: usage::Monitor::start(system::gpus()),
            dark: false,
            fit_step: 0,
            overflow: egui::Vec2::ZERO,
            threads: system::cpu_threads(),
            max_ram_gb: 0.0,
            mimalloc: true,
            verbose_log: true,
            gpu_device: String::new(),
            log_time: Default::default(),
            watch: Default::default(),
            gpus: system::gpus(),
            gpu_support: None,
            gpu_probe: None,
            estimate: None,
            estimate_text: None,
            probed_sage: String::new(),
            sage_version: (String::new(), None),
            viewer: Default::default(),
            xiview: None,
            xiview_fdr: Default::default(),
            xiview_loading: None,
            xiview_message: None,
            xiview_page: None,
            rawview: None,
            rawview_loading: None,
            rawview_message: None,
            rawview_page: None,
            explorer_loading: None,
            explorer_message: None,
            updates: update::Updates::load(),
            fasta_download: Default::default(),
        };
        if let Some(state) = state_path()
            .and_then(|p| std::fs::read_to_string(p).ok())
            .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
        {
            let text = |k: &str| state.get(k).and_then(|v| v.as_str()).unwrap_or("").to_string();
            app.sage_exe = text("sage_exe");
            app.converter_exe = text("converter_exe");
            app.convert_raw = state.get("convert_raw").and_then(|v| v.as_bool()).unwrap_or(false);
            app.parquet = state.get("parquet").and_then(|v| v.as_bool()).unwrap_or(false);
            app.telemetry = usage_statistics(&state);
            app.dark = state.get("dark").and_then(|v| v.as_bool()).unwrap_or(false);
            if let Some(n) = state.get("threads").and_then(|v| v.as_u64()) {
                app.threads = (n as usize).clamp(1, system::cpu_threads());
            }
            app.max_ram_gb = state.get("max_ram_gb").and_then(|v| v.as_f64()).unwrap_or(0.0).max(0.0);
            app.mimalloc = state.get("allocator").and_then(|v| v.as_str()) != Some("system");
            app.verbose_log = verbose_log(&state);
            app.gpu_device = text("gpu_device");
            app.log_time = logview::TimeShown::from_key(state.get("log_time").and_then(|v| v.as_str()).unwrap_or(""));
            if let Some(Ok(s)) = state.get("config").map(Settings::from_json) {
                app.s = s;
            }
        }
        // the sage.exe next to sage-gui.exe comes first, whatever was used
        // before: the two are released together (an older one elsewhere
        // stops at settings it does not know)
        if let Some(beside) = runner::find_sage() {
            app.sage_exe = beside.display().to_string();
        }
        // a missing sage.exe, one elsewhere or of another version: said at once
        app.problems = app.sage_checks();
        if app.converter_exe.is_empty() {
            app.converter_exe = runner::find_msconvert()
                .map(|p| p.display().to_string())
                .unwrap_or_default();
        }
        theme::install(ctx, app.dark);
        app
    }

    fn save_state(&self) {
        let Some(path) = state_path() else { return };
        let state = serde_json::json!({
            "sage_exe": self.sage_exe,
            "converter_exe": self.converter_exe,
            "convert_raw": self.convert_raw,
            "parquet": self.parquet,
            "usage_statistics": self.telemetry,
            "dark": self.dark,
            "threads": self.threads,
            "max_ram_gb": self.max_ram_gb,
            "allocator": if self.mimalloc { "mimalloc" } else { "system" },
            "log_level": if self.verbose_log { "verbose" } else { "normal" },
            "gpu_device": self.gpu_device,
            "log_time": self.log_time.key(),
            "config": self.s.to_json(&self.s.spectra),
        });
        if let Some(dir) = path.parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        let _ = std::fs::write(path, serde_json::to_string_pretty(&state).unwrap_or_default());
    }

    fn running(&self) -> bool {
        self.job.as_ref().is_some_and(Job::is_running)
    }

    fn load_config(&mut self) {
        let Some(path) = rfd::FileDialog::new()
            .set_title("Load Sage configuration")
            .add_filter("Sage configuration (JSON)", &["json"])
            .pick_file()
        else {
            return;
        };
        let loaded = std::fs::read_to_string(&path)
            .map_err(|e| e.to_string())
            .and_then(|t| serde_json::from_str(&t).map_err(|e| e.to_string()))
            .and_then(|v| Settings::from_json(&v));
        match loaded {
            Ok(s) => {
                self.s = s;
                self.problems = vec![(false, format!("Loaded {}", path.display()))];
            }
            Err(e) => self.problems = vec![(true, format!("Could not load {}: {e}", path.display()))],
        }
    }

    fn save_config(&mut self) {
        let mut dialog = rfd::FileDialog::new()
            .set_title("Save Sage configuration")
            .add_filter("Sage configuration (JSON)", &["json"])
            .set_file_name("sage_search.json");
        if !self.s.output_directory.is_empty() {
            dialog = dialog.set_directory(&self.s.output_directory);
        }
        let Some(path) = dialog.save_file() else { return };
        let text = serde_json::to_string_pretty(&self.s.to_json(&self.s.spectra)).unwrap_or_default();
        match std::fs::write(&path, text) {
            Ok(()) => {
                self.problems = vec![(false, format!("Saved {}", path.display()))];
                self.last_saved = Some(path);
            }
            Err(e) => self.problems = vec![(true, format!("Could not save {}: {e}", path.display()))],
        }
    }

    /// Show a results folder on the "Annotated spectra" tab
    fn view_spectra(&mut self, out: &Path) {
        self.viewer.open(&out.display().to_string());
        self.tab = Tab::Viewer;
    }

    /// Show the crosslinks of a results folder in xiVIEW, in the web browser:
    /// the local server is started on first use and the folder loaded into
    /// it in the background (see `poll_xiview`)
    fn open_xiview(&mut self, folder: &Path) {
        if self.xiview_loading.is_some() {
            return;
        }
        let Some(root) = xiview::server::app_folder() else {
            self.xiview_message = Some((
                true,
                "xiVIEW is not installed: the xiview folder that comes with sage-gui.exe is missing next to it.".into(),
            ));
            return;
        };
        if self.xiview.is_none() {
            match xiview::server::Server::start(root) {
                Ok(server) => self.xiview = Some(std::sync::Arc::new(server)),
                Err(e) => {
                    self.xiview_message = Some((true, e));
                    return;
                }
            }
        }
        let Some(server) = self.xiview.clone() else { return };
        let fdr = self.xiview_fdr;
        if let Some(name) = server.has(folder, fdr) {
            let url = server.url(&name);
            self.show_xiview(&name, url);
            return;
        }
        let (tx, rx) = std::sync::mpsc::channel();
        let folder_path = folder.to_path_buf();
        std::thread::spawn(move || {
            let _ = tx.send(server.add(&folder_path, fdr));
        });
        self.xiview_loading = Some(rx);
        self.xiview_message = Some((false, format!("xiVIEW: loading {}…", folder.display())));
    }

    /// A results folder loaded for xiVIEW: open its page
    fn poll_xiview(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.xiview_loading else { return };
        match rx.try_recv() {
            Ok(result) => {
                self.xiview_loading = None;
                match (result, self.xiview.clone()) {
                    (Ok(name), Some(server)) => self.show_xiview(&name, server.url(&name)),
                    (Err(e), _) => self.xiview_message = Some((true, format!("xiVIEW: {e}"))),
                    (Ok(_), None) => self.xiview_message = Some((true, "xiVIEW: the server stopped".into())),
                }
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(200)),
            Err(std::sync::mpsc::TryRecvError::Disconnected) => self.xiview_loading = None,
        }
    }

    /// Open a results folder's xiVIEW page in the default web browser
    fn show_xiview(&mut self, name: &str, url: String) {
        self.xiview_message = Some(match open_url(&url) {
            Ok(()) => (false, format!("xiVIEW: {name} opened in your web browser (keep sage-gui open while you use it)")),
            Err(e) => (true, format!("xiVIEW: your web browser did not open ({e}): open the page with the link")),
        });
        self.xiview_page = Some(url);
    }

    /// The last xiVIEW message and a link to its page (to open it again)
    fn xiview_status(&self, ui: &mut Ui) {
        if let Some((error, text)) = &self.xiview_message {
            let color = if *error { theme::status_of(ui).bad } else { theme::muted(ui) };
            ui.label(RichText::new(text).color(color).small());
        }
        if let (Some(url), None) = (&self.xiview_page, &self.xiview_loading) {
            ui.hyperlink_to(RichText::new("open the xiVIEW page").small(), url)
                .on_hover_text(format!("{url}\nThe page works while sage-gui is open."));
        }
    }

    /// Open the raw-data viewer in the default web browser: empty, or with a
    /// results folder (read in the background, see `poll_rawview`), and one
    /// of its matches (spectrum file, spectrum id, two-peptide match or not)
    fn open_rawview(&mut self, folder: Option<&Path>, picked: Option<(String, String, bool)>) {
        if self.rawview_loading.is_some() {
            return;
        }
        let server = match self.local_server() {
            Ok(server) => server,
            Err(e) => {
                self.rawview_message = Some((true, e));
                return;
            }
        };
        let theme = if self.dark { "dark" } else { "light" }.to_string();
        let Some(folder) = folder.map(Path::to_path_buf) else {
            let url = server.url(&[("theme", theme)]);
            self.show_rawview(url);
            return;
        };
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let result = server.open_results(&folder).map(|id| {
                let mut extra = vec![("theme", theme), ("results", id.to_string())];
                if let Some((file, scan, crosslinks)) = picked {
                    if let Some((table, row)) = server.find_row(id, &file, &scan, crosslinks) {
                        extra.push(("table", table));
                        extra.push(("row", row.to_string()));
                    }
                }
                server.url(&extra)
            });
            let _ = tx.send(result);
        });
        self.rawview_loading = Some(rx);
        self.rawview_message = Some((false, "Raw-data viewer: reading the results…".into()));
    }

    /// XNova's local web server (the raw-data viewer, and results explorers
    /// that read their tables from a folder), started when first needed
    fn local_server(&mut self) -> Result<std::sync::Arc<rawview::server::Server>, String> {
        if let Some(server) = &self.rawview {
            return Ok(server.clone());
        }
        let server = std::sync::Arc::new(rawview::server::Server::start()?);
        self.rawview = Some(server.clone());
        Ok(server)
    }

    /// A results folder read for the raw-data viewer: open its page
    fn poll_rawview(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.rawview_loading else { return };
        match rx.try_recv() {
            Ok(result) => {
                self.rawview_loading = None;
                match result {
                    Ok(url) => self.show_rawview(url),
                    Err(e) => self.rawview_message = Some((true, format!("Raw-data viewer: {e}"))),
                }
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(200)),
            Err(std::sync::mpsc::TryRecvError::Disconnected) => self.rawview_loading = None,
        }
    }

    fn show_rawview(&mut self, url: String) {
        self.rawview_message = Some(match open_url(&url) {
            Ok(()) => (false, "Raw-data viewer opened in your web browser (keep XNova open while you use it)".into()),
            Err(e) => (true, format!("Raw-data viewer: your web browser did not open ({e}): open the page with the link")),
        });
        self.rawview_page = Some(url);
    }

    /// Open a results folder's explorer (`explorer.html`) in the web
    /// browser; sage.exe writes it first for a folder searched before it
    /// existed, or searched again since
    fn open_explorer(&mut self, folder: &Path) {
        if self.explorer_loading.is_some() {
            return;
        }
        let page = folder.join("explorer.html");
        let modified = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
        let fresh = match (modified(&page), modified(&folder.join("results.json"))) {
            (Some(page), Some(results)) => page >= results,
            _ => false,
        };
        if fresh {
            self.show_explorer(&page);
            return;
        }
        let (sage, folder) = (PathBuf::from(&self.sage_exe), folder.to_path_buf());
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(runner::write_explorer(&sage, &folder));
        });
        self.explorer_loading = Some(rx);
        self.explorer_message = Some((false, "Results explorer: writing explorer.html…".into()));
    }

    /// sage.exe has written a folder's explorer: open it
    fn poll_explorer(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.explorer_loading else { return };
        match rx.try_recv() {
            Ok(result) => {
                self.explorer_loading = None;
                match result {
                    Ok(page) => self.show_explorer(&page),
                    Err(e) => self.explorer_message = Some((true, format!("Results explorer: {e}"))),
                }
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(200)),
            Err(std::sync::mpsc::TryRecvError::Disconnected) => self.explorer_loading = None,
        }
    }

    fn show_explorer(&mut self, page: &Path) {
        // through the local server: the page shows its identifications'
        // spectra from there, and a large experiment's page reads its tables
        // from the folder beside it (a browser allows both over http only)
        let folder = page.parent().unwrap_or(Path::new("."));
        let served = self.local_server().and_then(|server| server.open_explorer(folder));
        if let Ok(url) = served {
            self.explorer_message = Some(match open_url(&url) {
                Ok(()) => (false, "Results explorer opened in your web browser (its spectra come through XNova: keep XNova open while you use it)".into()),
                Err(e) => (true, format!("Results explorer: your web browser did not open ({e})")),
            });
            return;
        }
        // no local server: the page itself, without spectra (and a large
        // experiment's page cannot read its tables)
        let note = if explorer_reads_folder(page) { "; this experiment's page reads its tables through XNova, which could not serve it" } else { "" };
        self.explorer_message = Some(match open_url(&file_url(page)) {
            Ok(()) => (!note.is_empty(), format!("Results explorer opened in your web browser{note}")),
            Err(e) => (true, format!("Results explorer: your web browser did not open ({e}); open {} yourself", page.display())),
        });
    }

    /// The last results-explorer message
    fn explorer_status(&self, ui: &mut Ui) {
        if self.explorer_loading.is_some() {
            ui.spinner();
        }
        if let Some((error, text)) = &self.explorer_message {
            let color = if *error { theme::status_of(ui).bad } else { theme::muted(ui) };
            ui.label(RichText::new(text).color(color).small());
        }
    }

    /// The last raw-data viewer message and a link to its page
    fn rawview_status(&self, ui: &mut Ui) {
        if self.rawview_loading.is_some() {
            ui.spinner();
        }
        if let Some((error, text)) = &self.rawview_message {
            let color = if *error { theme::status_of(ui).bad } else { theme::muted(ui) };
            ui.label(RichText::new(text).color(color).small());
        }
        if let (Some(url), None) = (&self.rawview_page, &self.rawview_loading) {
            ui.hyperlink_to(RichText::new("open the raw-data viewer").small(), url)
                .on_hover_text("The page works while XNova is open.");
        }
    }

    /// "Open in xiVIEW" with the choice of crosslinks, and its last message
    fn xiview_controls(&mut self, ui: &mut Ui, folder: &Path) {
        let ready = folder.join("crosslinks.sage.tsv").is_file() && self.xiview_loading.is_none();
        ui.horizontal(|ui| {
            if ui
                .add_enabled(ready, egui::Button::new("Open in xiVIEW"))
                .on_hover_text(XIVIEW_TIP)
                .on_disabled_hover_text("Needs a crosslink search's results (crosslinks.sage.tsv).")
                .clicked()
            {
                self.open_xiview(folder);
            }
            use xiview::data::Fdr;
            let label = |f: Fdr| format!("crosslinks at XNova's {} FDR", f.percent());
            ComboBox::from_id_salt("xiview_fdr")
                .selected_text(label(self.xiview_fdr))
                .width(230.0)
                .show_ui(ui, |ui| {
                    for f in Fdr::LEVELS {
                        ui.selectable_value(&mut self.xiview_fdr, f, label(f));
                    }
                })
                .response
                .on_hover_text(
                    "xiVIEW gets the crosslink matches XNova's reports accept at this FDR: target-target, \
                     the best match of each spectrum, with both the CSM q-value and the crosslink q-value \
                     within it (at 1%: the rows of crosslinks_FDRfiltered.sage.tsv). No decoys; shown as \
                     passing, and xiVIEW's own decoy-based FDR is not used.",
                );
            if self.xiview_loading.is_some() {
                ui.spinner();
            }
        });
        ui.horizontal(|ui| self.xiview_status(ui));
    }

    /// What is wrong with the sage.exe set to run (see [`runner::sage_problems`]);
    /// its version is asked once for each path
    fn sage_checks(&mut self) -> Vec<(bool, String)> {
        if self.sage_version.0 != self.sage_exe {
            self.sage_version = (self.sage_exe.clone(), runner::sage_version(Path::new(&self.sage_exe)));
        }
        let beside = runner::find_sage();
        runner::sage_problems(
            Path::new(&self.sage_exe),
            beside.as_deref(),
            runner::sage_beside().as_deref(),
            self.sage_version.1.as_deref(),
            env!("CARGO_PKG_VERSION"),
        )
    }

    /// Check the settings, write the configuration into the output folder
    /// and start converting / searching
    fn start_run(&mut self, ctx: &egui::Context) {
        let (mut errors, mut warnings) = self.s.check();
        for (is_error, message) in self.sage_checks() {
            if is_error {
                errors.push(message);
            } else {
                warnings.push(message);
            }
        }
        // Only non-cleavable searches use the backend (see Crosslinking tab)
        let xl = &self.s.crosslink;
        if xl.enabled && !xl.is_cleavable() && xl.backend == Backend::Gpu {
            match &self.gpu_support {
                Some(system::GpuSupport::Yes(_)) => {}
                Some(system::GpuSupport::No) => errors.push(
                    "Crosslink backend gpu: this sage.exe was built without GPU support (Files > Resources). \
                     Choose cpu or auto, or rebuild sage.exe (GPU support is included by default: cargo build --release -p sage-cli)."
                        .into(),
                ),
                _ => warnings.push(
                    "Crosslink backend gpu: GPU support of sage.exe is unknown (Files > Resources); \
                     the search fails if it has none."
                        .into(),
                ),
            }
        }
        let has_raw = self.s.spectra.iter().any(|f| Settings::is_thermo_raw(f));
        let convert = has_raw && self.convert_raw;
        if convert && !Path::new(&self.converter_exe).is_file() {
            errors.push(
                "Thermo .raw files are set to be converted to mzML first, but no converter is set: \
                 install ProteoWizard (msconvert) or ThermoRawFileParser and set it under Files > \
                 Programs, or let sage.exe read the .raw files directly."
                    .into(),
            );
        }
        // reporter S/N: a .raw file read directly has its noise; a converted
        // mzML needs noise arrays
        let tmt_sn = self.s.tmt != Tmt::None && self.s.tmt_sn;
        if convert && tmt_sn && !runner::is_thermorawfileparser(Path::new(&self.converter_exe)) {
            warnings.push(
                "TMT signal-to-noise: Sage divides each reporter intensity by the mzML's noise array. \
                 sage-gui asks ThermoRawFileParser for its noise data (-N); with msconvert, check that \
                 the converted files carry noise arrays, or S/N is not applied."
                    .into(),
            );
        }
        self.problems = errors
            .iter()
            .map(|e| (true, e.clone()))
            .chain(warnings.iter().map(|w| (false, w.clone())))
            .collect();
        if !errors.is_empty() {
            return;
        }

        let out = PathBuf::from(&self.s.output_directory);
        if let Err(e) = std::fs::create_dir_all(&out) {
            self.problems.push((true, format!("Could not create {}: {e}", out.display())));
            return;
        }
        // files converted with noise data are kept apart: a file converted
        // earlier without it is not reused for a signal-to-noise search
        let converted_dir = out.join(if tmt_sn { "converted_mzML_noise" } else { "converted_mzML" });
        let mut steps = Vec::new();
        let mut spectra = Vec::new();
        for f in &self.s.spectra {
            if convert && Settings::is_thermo_raw(f) {
                let raw = Path::new(f);
                let _ = std::fs::create_dir_all(&converted_dir);
                steps.push(runner::conversion_step(
                    Path::new(&self.converter_exe),
                    raw,
                    &converted_dir,
                    tmt_sn,
                ));
                spectra.push(runner::converted_path(raw, &converted_dir).display().to_string());
            } else {
                spectra.push(f.clone());
            }
        }

        let config_path = out.join("sage_search.json");
        let text = serde_json::to_string_pretty(&self.s.to_json(&spectra)).unwrap_or_default();
        if let Err(e) = std::fs::write(&config_path, text) {
            self.problems.push((true, format!("Could not write {}: {e}", config_path.display())));
            return;
        }

        let mut args = vec![config_path.into_os_string(), "--threads".into(), self.threads.to_string().into()];
        args.push("--allocator".into());
        args.push(if self.mimalloc { "mimalloc" } else { "system" }.into());
        if self.parquet && !self.s.crosslink.enabled {
            args.push("--parquet".into());
        }
        if self.telemetry {
            args.push("--send-usage-statistics".into());
        }
        // sage.exe stops itself at the limit, with a message (Windows' cap stays as a backstop)
        // the GPU of a non-cleavable crosslink search, if one was chosen
        if self.s.crosslink.enabled && !self.gpu_device.is_empty() {
            args.push("--gpu".into());
            args.push(self.gpu_device.clone().into());
        }
        if self.max_ram_gb > 0.0 {
            args.push("--max-memory".into());
            args.push(format!("{:.2}", self.max_ram_gb).into());
        }
        steps.push(Step {
            title: "Sage search".into(),
            program: PathBuf::from(&self.sage_exe),
            args,
            skip_if_exists: None,
            memory_limit: (self.max_ram_gb > 0.0).then(|| (self.max_ram_gb * system::GB) as u64),
            // Verbose: sage.exe's detail messages too
            env: if self.verbose_log {
                vec![("SAGE_LOG".to_string(), "error,sage=debug".to_string())]
            } else {
                Vec::new()
            },
        });
        self.save_state();
        let xl = &self.s.crosslink;
        self.tracker = Some(progress::Tracker::new(progress::Plan {
            files: spectra.len(),
            raw_files: if convert { self.s.spectra.iter().filter(|f| Settings::is_thermo_raw(f)).count() } else { 0 },
            crosslink: xl.enabled,
            linear: xl.enabled && xl.linear_search,
            linear_proteins: xl.enabled && xl.linear_search && xl.linear_proteins,
            linear_spectra: xl.enabled && xl.linear_search && xl.skip_linear_spectra,
            quant: self.s.lfq || self.s.tmt != Tmt::None || self.s.labels.enabled,
            gpu_backend: xl.enabled && matches!(xl.backend, Backend::Gpu | Backend::Auto),
            output_dir: out.clone(),
        }));
        self.watch = Watch::default();
        self.job = Some(Job::start(steps, ctx.clone()));
        self.figures = None;
        self.tab = Tab::Progress;
    }

    /// Feed new log lines to the tracker, and close it when the job ends
    fn follow_job(&mut self, ctx: &egui::Context) {
        // the figures written in the background: listed with the search's
        // outputs, what they show in the log (saved again with it)
        if let (Some(rx), Some(tracker)) = (&self.figures, &mut self.tracker) {
            match rx.try_recv() {
                Ok((written, warnings, notes)) => {
                    for path in written {
                        let size = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
                        tracker.outputs.push((path, size));
                    }
                    tracker.warnings.extend(warnings);
                    if let (Some(job), false) = (&self.job, notes.is_empty()) {
                        for note in &notes {
                            job.note(note);
                        }
                        self.watch.saved = false;
                        self.watch.save_quietly = true;
                    }
                    self.figures = None;
                }
                Err(std::sync::mpsc::TryRecvError::Empty) => {}
                Err(std::sync::mpsc::TryRecvError::Disconnected) => self.figures = None,
            }
        }
        let (Some(job), Some(tracker)) = (&self.job, &mut self.tracker) else { return };
        let total = job.total.load(std::sync::atomic::Ordering::Relaxed);
        let log = job.log.lock().unwrap().lines.clone();
        tracker.update(&log, total);
        if job.is_running() {
            // notes on the running search: XNova's and the computer's CPU and
            // memory every minute, and a word when sage.exe has written nothing for 2 minutes
            let now = std::time::Instant::now();
            if total != self.watch.lines {
                self.watch.lines = total;
                self.watch.quiet_since = now;
                self.watch.quiet_noted = false;
            }
            let usage = self.usage.latest(ctx).map(|u| {
                format!(
                    "XNova: CPU {:.0}%, RAM {:.1} GB; computer: CPU {:.0}%, RAM {:.1} of {:.1} GB in use",
                    u.own_cpu,
                    u.own_ram as f64 / system::GB,
                    u.cpu,
                    u.ram_used as f64 / system::GB,
                    u.ram_total as f64 / system::GB
                )
            });
            if now - self.watch.usage_noted >= std::time::Duration::from_secs(60) {
                if let Some(usage) = &usage {
                    job.note(usage);
                }
                self.watch.usage_noted = now;
            }
            if !self.watch.quiet_noted && now - self.watch.quiet_since >= std::time::Duration::from_secs(120) {
                let usage = usage.map(|u| format!("; {u}")).unwrap_or_default();
                job.note(&format!("sage.exe has written nothing for 2 minutes and is still running{usage}"));
                self.watch.quiet_noted = true;
            }
            // our own notes do not count as sage.exe's output
            self.watch.lines = job.total.load(std::sync::atomic::Ordering::Relaxed);
        } else if !self.watch.saved {
            // the whole log next to the results, once the search has ended
            self.watch.saved = true;
            let out = tracker.plan.output_dir.clone();
            let text = {
                let log = job.log.lock().unwrap();
                log.stamps.first().map(|first| (first.file_stamp(), logview::text(&log, self.log_time.with_clock())))
            };
            if let Some((stamp, text)) = text {
                let path = out.join(format!("xnova_log_{stamp}.txt"));
                match std::fs::write(&path, text) {
                    // saved again with the figures' notes: said once
                    Ok(()) if self.watch.save_quietly => {}
                    Ok(()) => job.note(&format!("log saved to {}", path.display())),
                    Err(e) => job.note(&format!("log not saved to {}: {e}", path.display())),
                }
            }
        }
        match job.status() {
            Status::Running(_) => {}
            Status::Finished if tracker.state != progress::State::Finished => {
                tracker.finish(progress::State::Finished, None, &log);
                // timsTOF data: the mobiligrams next to the results; crosslink
                // searches: the crosslink plot. Written in the background so
                // the window stays responsive
                let out = tracker.plan.output_dir.clone();
                // the crosslink plot in the default template's style
                let style = self.library.circos_style();
                let (tx, rx) = std::sync::mpsc::channel();
                let ctx = ctx.clone();
                let _ = std::thread::Builder::new().name("figures".into()).spawn(move || {
                    let (mut written, mut warnings, mut notes) = (Vec::new(), Vec::new(), Vec::new());
                    match viewer::mobiligram::write_figures(&out) {
                        Ok(paths) => written.extend(paths),
                        Err(e) => warnings.push(format!("mobiligram not written: {e}")),
                    }
                    match viewer::circos::write_figures(&out, &style) {
                        Ok((paths, summary)) => {
                            written.extend(paths);
                            // what the plot shows, to compare with the files' table in the log
                            if let Some(summary) = summary {
                                notes.push(format!("crosslink plot ({}\\): {summary}", viewer::circos::FOLDER));
                            }
                        }
                        Err(e) => warnings.push(format!("crosslink plot not written: {e}")),
                    }
                    // the target-decoy figures of a crosslink search
                    match viewer::fdr::write_figures(&out) {
                        Ok((paths, note)) => {
                            written.extend(paths);
                            notes.extend(note);
                        }
                        Err(e) => warnings.push(format!("FDR figures not written: {e}")),
                    }
                    let _ = tx.send((written, warnings, notes));
                    ctx.request_repaint();
                });
                self.figures = Some(rx);
            }
            Status::Finished => {}
            Status::Cancelled => tracker.finish(progress::State::Cancelled, None, &log),
            Status::Failed(e) => tracker.finish(progress::State::Failed, Some(&e), &log),
        }
    }

    /// Start-up only: record how far `tab` overflows the scroll area, and
    /// once every tab has been measured, grow the window so the widest tab
    /// fits and the tallest needs no scrolling (limited by the screen). Each
    /// tab is drawn invisibly for two frames, since grids size their rows and
    /// columns from the previous frame.
    fn measure_step(&mut self, ctx: &egui::Context, overflow: egui::Vec2) {
        if self.fit_step % 2 == 1 {
            self.overflow = self.overflow.max(overflow);
        }
        self.fit_step += 1;
        ctx.request_repaint();
        if self.fit_step < FIT_STEPS || (self.overflow.x <= 0.0 && self.overflow.y <= 0.0) {
            return;
        }
        // egui-winit reports the monitor in physical pixels
        let monitor = ctx.input(|i| i.viewport().monitor_size).map(|m| m / ctx.pixels_per_point());
        let (size, position) = fitted_window(ctx.screen_rect().size(), self.overflow, monitor);
        if let Some(position) = position {
            ctx.send_viewport_cmd(egui::ViewportCommand::OuterPosition(position));
        }
        ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(size));
    }

    fn handle_dropped_files(&mut self, ctx: &egui::Context) {
        let dropped: Vec<PathBuf> = ctx.input(|i| {
            i.raw.dropped_files.iter().filter_map(|f| f.path.clone()).collect()
        });
        for path in dropped {
            let lower = path.to_string_lossy().to_ascii_lowercase();
            let text = path.display().to_string();
            if [".fasta", ".fa", ".faa", ".fas"].iter().any(|e| lower.ends_with(e)) {
                // a two-database search: fill Database 1, then Database 2
                if !self.s.two_databases() {
                    self.s.fasta = text;
                } else if self.s.database_1.trim().is_empty() {
                    self.s.database_1 = text;
                } else {
                    self.s.database_2 = text;
                }
            } else if lower.ends_with(".json") {
                // ignored: use "Load settings" so a drop never silently replaces everything
            } else if !self.s.spectra.contains(&text) {
                self.s.spectra.push(text);
            }
        }
    }
}

impl eframe::App for SageGui {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.draw(ctx);
    }
}

impl SageGui {
    /// One frame of the whole window (the screenshot tests draw it off-screen)
    fn draw(&mut self, ctx: &egui::Context) {
        self.handle_dropped_files(ctx);
        self.follow_job(ctx);
        self.poll_xiview(ctx);
        self.poll_rawview(ctx);
        self.poll_explorer(ctx);
        // a new XNova version: asked once at start, after the user's yes
        self.updates.poll();
        self.updates.start(ctx);
        // the FASTA fields' Download window: a finished download fills its field
        if let Some((target, path)) = self.fasta_download.show(ctx) {
            let path = path.display().to_string();
            match target {
                databases::Target::Fasta => self.s.fasta = path,
                databases::Target::Database1 => self.s.database_1 = path,
                databases::Target::Database2 => self.s.database_2 = path,
            }
        }
        if ctx.input(|i| i.viewport().close_requested()) {
            if let Some(job) = &self.job {
                job.cancel();
            }
            self.save_state();
        }

        // the bars' ribbons (theme::bar_end) replace their separator lines
        egui::TopBottomPanel::top("toolbar").show_separator_line(false).show(ctx, |ui| {
            let backdrop = theme::bar_start(ui);
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                if ui
                    .button("Load settings…")
                    .on_hover_text("Open an existing Sage JSON configuration and fill in every field from it.")
                    .clicked()
                {
                    self.load_config();
                }
                if ui
                    .button("Save settings…")
                    .on_hover_text(
                        "Save the current settings as a Sage JSON configuration. It can be run \
                         later from the command line:  sage.exe settings.json",
                    )
                    .clicked()
                {
                    self.save_config();
                }
                if ui
                    .button("Reset to defaults")
                    .on_hover_text("Restore default search settings. Your file selections are kept.")
                    .clicked()
                {
                    let files = (
                        std::mem::take(&mut self.s.fasta),
                        std::mem::take(&mut self.s.spectra),
                        std::mem::take(&mut self.s.output_directory),
                        std::mem::take(&mut self.s.database_1),
                        std::mem::take(&mut self.s.database_2),
                    );
                    self.s = Settings::default();
                    (self.s.fasta, self.s.spectra, self.s.output_directory, self.s.database_1, self.s.database_2) =
                        files;
                }
                ui.toggle_value(&mut self.show_json, "Show JSON")
                    .on_hover_text("Show the configuration file that will be passed to sage.exe.");
                ui.add_space(8.0);
                if ui.add(theme::tone_button(ui, "Raw data viewer…", theme::Tone::Accent)).on_hover_text(RAWVIEW_TIP).clicked() {
                    self.open_rawview(None, None);
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if theme::theme_switch(ui, &mut self.dark) {
                        theme::set_dark(ctx, self.dark);
                    }
                    // right to left: left of the theme switch
                    ui.add_space(12.0);
                    theme::github_link(ui, REPO_URL);
                    // ...and a newer version, left of this one's
                    if let Some(version) = self.updates.newer().map(|(v, _)| v) {
                        ui.add_space(8.0);
                        let tip = format!("XNova {version} has been released; you have {}. Click for more.", self.updates.own());
                        if ui
                            .add(theme::tone_button(ui, &format!("{version} available"), theme::Tone::Accent))
                            .on_hover_text(tip)
                            .clicked()
                        {
                            self.updates.notice_open = !self.updates.notice_open;
                        }
                    }
                });
            });
            ui.add_space(2.0);
            ui.horizontal_wrapped(|ui| {
                for (tab, name) in Tab::ALL {
                    if tab == Tab::Progress {
                        let Some(state) = self.tracker.as_ref().map(|t| t.state) else { continue };
                        let selected = self.tab == tab;
                        let (fill, border) = progress_tab_colors(ui, state, selected);
                        let r = ui.add(
                            egui::Button::new(theme::bold(name)).selected(selected).fill(fill).stroke(egui::Stroke::NONE),
                        );
                        if r.clicked() {
                            self.tab = tab;
                        }
                        ui.painter().rect_stroke(
                            r.rect.expand(2.0),
                            4.0,
                            egui::Stroke::new(2.0_f32, border),
                            egui::StrokeKind::Outside,
                        );
                    } else {
                        ui.selectable_value(&mut self.tab, tab, theme::bold(name));
                    }
                }
            });
            ui.add_space(2.0);
            theme::bar_end(ui, backdrop, true);
        });

        egui::TopBottomPanel::bottom("actions").show_separator_line(false).show(ctx, |ui| {
            let backdrop = theme::bar_start(ui);
            // the ribbon covers the bar's top 3 px: room for it, then as much
            // space above the buttons as egui leaves below a row (its item
            // spacing), so that they sit in the middle of the bar
            ui.add_space(theme::RIBBON + ui.spacing().item_spacing.y);
            // the usage meters (Progress tab) and the search's status take their
            // room at the right first; the buttons and messages fill what is left
            // and wrap to a second row on a narrow window, rather than run under
            // the meters (all in one horizontal row, which takes one line's height
            // and grows if they wrap)
            ui.horizontal(|ui| {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if self.tab == Tab::Progress {
                        ui.add_space(12.0);
                        self.usage_meters(ui);
                        ui.add_space(12.0);
                    }
                    // the search's status, kept whole beside them (right to left: the
                    // label, then its mark)
                    if let Some(job) = &self.job {
                        use theme::StepMark;
                        let (mark, text, color) = match job.status() {
                            Status::Running(step) => (StepMark::Running, format!("Running: {step}"), theme::accent_text(ui)),
                            Status::Finished => (StepMark::Done, "Finished".to_string(), theme::status_of(ui).ok),
                            Status::Failed(_) => (
                                StepMark::Failed,
                                "Failed: see the Progress tab for what went wrong".to_string(),
                                theme::status_of(ui).bad,
                            ),
                            Status::Cancelled => (StepMark::Cancelled, "Cancelled".to_string(), Color32::GRAY),
                        };
                        ui.label(RichText::new(text).color(color));
                        theme::step_mark(ui, mark);
                    }
                    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center).with_main_wrap(true), |ui| {
                        let running = self.running();
                        let run = ui
                            .add_enabled(!running, theme::tone_button(ui, "▶ Run search", theme::Tone::Accent))
                            .on_hover_text(
                                "Check the settings, write sage_search.json into the output folder and run \
                                 sage.exe (converting Thermo .raw files to mzML first if set under Files > Programs).",
                            );
                        if run.clicked() {
                            self.start_run(ctx);
                        }
                        if ui.add_enabled(running, theme::tone_button(ui, "■ Cancel", theme::Tone::Tan)).clicked() {
                            if let Some(job) = &self.job {
                                job.cancel();
                            }
                        }
                        let out = self.s.output_directory.clone();
                        if ui
                            .add_enabled(Path::new(&out).is_dir(), egui::Button::new("Open results folder"))
                            .on_hover_text("Open the output folder in Explorer.")
                            .clicked()
                        {
                            let _ = std::process::Command::new("explorer").arg(&out).spawn();
                        }
                        if ui
                            .add_enabled(
                                !running && Path::new(&out).join("results.json").is_file(),
                                egui::Button::new("View spectra"),
                            )
                            .on_hover_text(VIEW_TIP)
                            .clicked()
                        {
                            self.view_spectra(Path::new(&out));
                        }
                        if ui
                            .add_enabled(
                                !running && self.xiview_loading.is_none() && Path::new(&out).join("crosslinks.sage.tsv").is_file(),
                                egui::Button::new("Open in xiVIEW"),
                            )
                            .on_hover_text(XIVIEW_TIP)
                            .clicked()
                        {
                            self.open_xiview(Path::new(&out));
                        }
                        if self.xiview_loading.is_some() {
                            ui.spinner();
                        }
                        if ui
                            .add_enabled(
                                !running && self.rawview_loading.is_none() && Path::new(&out).join("results.json").is_file(),
                                egui::Button::new("Open in raw data viewer"),
                            )
                            .on_hover_text(RAWVIEW_RESULTS_TIP)
                            .clicked()
                        {
                            self.open_rawview(Some(Path::new(&out)), None);
                        }
                        if ui
                            .add_enabled(
                                !running && self.explorer_loading.is_none() && Path::new(&out).join("results.json").is_file(),
                                egui::Button::new("Open results explorer"),
                            )
                            .on_hover_text(EXPLORER_TIP)
                            .clicked()
                        {
                            self.open_explorer(Path::new(&out));
                        }
                        if self.tab != Tab::Viewer {
                            self.xiview_status(ui);
                            self.rawview_status(ui);
                            self.explorer_status(ui);
                        }
                    });
                });
            });
            // egui keeps its item spacing below the row only when something
            // follows it: as much space below the buttons as above
            ui.add_space(0.0);
            theme::bar_end(ui, backdrop, false);
        });

        // Settings problems and load/save messages; the search log is on the Progress tab
        if !self.problems.is_empty() {
            egui::TopBottomPanel::bottom("problems").show(ctx, |ui| {
                ui.add_space(4.0);
                egui::ScrollArea::vertical().max_height(160.0).show(ui, |ui| {
                    for (is_error, msg) in &self.problems {
                        let (icon, color) = if *is_error {
                            ("✖", theme::status_of(ui).bad)
                        } else {
                            ("ℹ", theme::status_of(ui).info)
                        };
                        ui.label(RichText::new(format!("{icon} {msg}")).color(color));
                    }
                });
                ui.add_space(2.0);
            });
        }

        if self.tab == Tab::Progress {
            self.progress_log(ctx);
        }

        if self.show_json {
            let text = serde_json::to_string_pretty(&self.s.to_json(&self.s.spectra)).unwrap_or_default();
            egui::Window::new("Configuration JSON")
                .open(&mut self.show_json)
                .default_size([520.0, 560.0])
                .show(ctx, |ui| {
                    if ui.button("Copy").clicked() {
                        ui.ctx().copy_text(text.clone());
                    }
                    egui::ScrollArea::both().show(ui, |ui| {
                        ui.label(RichText::new(&text).monospace().size(12.0));
                    });
                });
        }

        egui::CentralPanel::default().show(ctx, |ui| {
            let measuring = self.fit_step < FIT_STEPS;
            let tab = if measuring { Tab::ALL[self.fit_step / 2].0 } else { self.tab };
            let out = egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                if measuring {
                    ui.set_invisible();
                }
                ui.add_space(6.0);
                let running = self.running();
                ui.add_enabled_ui(!running, |ui| match tab {
                    Tab::Files => self.files_tab(ui),
                    Tab::Database => database_tab(ui, &mut self.s),
                    Tab::Modifications => {
                        modifications_tab(ui, &mut self.s, &mut self.unimod, &mut self.library, &mut self.library_ed)
                    }
                    Tab::Spectra => spectra_tab(ui, &mut self.s),
                    Tab::Scoring => scoring_tab(ui, &mut self.s),
                    Tab::Crosslink => crosslink_tab(ui, &mut self.s, &mut self.library, &mut self.library_ed),
                    Tab::Quant => {
                        if quant_tab(ui, &mut self.s) {
                            self.tab = Tab::Design;
                        }
                    }
                    Tab::Design => design_ui::design_tab(ui, &mut self.s, &mut self.design_ui),
                    Tab::Progress => self.progress_tab(ui),
                    Tab::Viewer => {
                        // the folder shown, else the output folder
                        let folder = if self.viewer.folder.trim().is_empty() {
                            self.s.output_directory.clone()
                        } else {
                            self.viewer.folder.clone()
                        };
                        if Path::new(&folder).join("crosslinks.sage.tsv").is_file() {
                            self.xiview_controls(ui, Path::new(&folder));
                            ui.add_space(4.0);
                        }
                        // the match picked, in its raw data (timsTOF runs)
                        let picked = self.viewer.picked();
                        if Path::new(&folder).join("results.json").is_file() {
                            ui.horizontal(|ui| {
                                let tims = picked.as_ref().is_some_and(|p| p.3);
                                if ui
                                    .add_enabled(tims && self.rawview_loading.is_none(), egui::Button::new("Show in raw data"))
                                    .on_hover_text(
                                        "Show the match picked below in XNova's raw-data viewer (in your web browser): \
                                         its precursor in its MS1 frame, the XIC of its isotopes, its mobilogram \
                                         and its annotated MS2, on the run's heat maps.",
                                    )
                                    .on_disabled_hover_text("Pick a match of a timsTOF (.d) or Thermo (.raw) run below.")
                                    .clicked()
                                {
                                    if let Some((file, scan, crosslinks, _)) = picked.clone() {
                                        self.open_rawview(Some(Path::new(&folder)), Some((file, scan, crosslinks)));
                                    }
                                }
                                self.rawview_status(ui);
                            });
                            ui.add_space(4.0);
                        }
                        self.viewer.ui(ui, &self.s.output_directory, &mut self.library)
                    }
                });
            });
            if measuring {
                self.measure_step(ctx, out.content_size - out.inner_rect.size());
            }
        });

        // over everything: the first-start choice, and the notice of a newer version
        self.updates.dialog(ctx);
        self.updates.notice(ctx);
    }
}

// ---------------------------------------------------------------------------
// Widgets

/// One labelled row in a two-column grid; `tip` shows on hover over both
/// The Crosslinking tab's names for the `precursors` choices
fn precursors_label(p: PrecursorSource) -> &'static str {
    match p {
        PrecursorSource::Instrument => "the instrument's only",
        PrecursorSource::Ms1 => "+ found in the MS1 scans (XNova, default)",
        PrecursorSource::File => "+ listed by PepPre or Bullseye",
    }
}

/// Add `path` as a line of `lines` (one path per line) unless it is one
fn add_line(lines: &mut String, path: &str) {
    if lines.lines().any(|l| l.trim() == path) {
        return;
    }
    if !lines.is_empty() && !lines.ends_with('\n') {
        lines.push('\n');
    }
    lines.push_str(path);
}

fn row(ui: &mut Ui, label: &str, tip: &str, add: impl FnOnce(&mut Ui) -> Response) {
    // the user guide's option tables are these rows' tooltips (guide.rs)
    #[cfg(test)]
    guide::note_row(label, tip);
    let muted = theme::muted(ui);
    ui.label(RichText::new(label).color(muted)).on_hover_text(tip);
    ui.horizontal(|ui| add(ui).on_hover_text(tip));
    ui.end_row();
}

fn grid(ui: &mut Ui, id: &str, add: impl FnOnce(&mut Ui)) {
    egui::Grid::new(id)
        .num_columns(2)
        .spacing([18.0, 8.0])
        .min_col_width(200.0)
        .show(ui, add);
}

fn heading(ui: &mut Ui, text: &str) {
    #[cfg(test)]
    guide::note_heading(text);
    theme::section(ui, text);
}

fn note(ui: &mut Ui, text: &str) {
    ui.label(RichText::new(text).weak());
    ui.add_space(4.0);
}

/// A number typed in, or stepped by `step` with the + / − buttons
fn num<T: egui::emath::Numeric>(ui: &mut Ui, v: &mut T, range: RangeInclusive<T>, step: f64) -> Response {
    theme::number(ui, v, range, step, |d| d)
}

fn mass(ui: &mut Ui, v: &mut f64) -> Response {
    theme::number(ui, v, -10_000.0..=10_000.0, 1.0, |d| d.max_decimals(6).suffix(" Da"))
}

/// A value Sage can choose itself: unchecked writes nothing to the JSON
fn optional<T: egui::emath::Numeric>(
    ui: &mut Ui,
    v: &mut Option<T>,
    fallback: T,
    auto: &str,
    range: RangeInclusive<T>,
    step: f64,
) -> Response {
    let mut on = v.is_some();
    let mut r = ui.checkbox(&mut on, "set");
    if on != v.is_some() {
        *v = on.then_some(fallback);
    }
    match v {
        Some(x) => r |= theme::number(ui, x, range, step, |d| d),
        None => r |= ui.label(RichText::new(auto).weak()),
    }
    r
}

const CHARGE_TIP: &str = "Precursor charge states to try when the file does not report one (or always, \
    with 'Override charge'). Default 2 to 4; crosslinked peptides are usually 3+ to 6+ (sometimes up to 8+).";

/// Precursor charge range; each bound is limited by the other so min <= max
fn charge_range(ui: &mut Ui, z: &mut (u8, u8)) -> Response {
    let hi = z.1;
    let r = theme::number(ui, &mut z.0, 1..=hi, 1.0, |d| d.prefix("from ").suffix("+"));
    let lo = z.0;
    r | theme::number(ui, &mut z.1, lo..=10, 1.0, |d| d.prefix("to ").suffix("+"))
}

fn tolerance(ui: &mut Ui, id: &str, t: &mut Tolerance) -> Response {
    let step = if t.unit == TolUnit::Ppm { 1.0 } else { 0.01 };
    let any = -10_000.0..=10_000.0;
    let mut r = theme::number(ui, &mut t.lo, any.clone(), step, |d| d.max_decimals(4).prefix("from "));
    r |= theme::number(ui, &mut t.hi, any, step, |d| d.max_decimals(4).prefix("to "));
    r |= ComboBox::from_id_salt(id)
        .width(70.0)
        .selected_text(t.unit.key())
        .show_ui(ui, |ui| {
            ui.selectable_value(&mut t.unit, TolUnit::Ppm, "ppm");
            ui.selectable_value(&mut t.unit, TolUnit::Da, "da");
        })
        .response;
    r
}

/// A FASTA file's field: its path, Browse… and Download… (a proteome from
/// UniProt, databases.rs); `download` is set when Download… is clicked
fn fasta_field(ui: &mut Ui, value: &mut String, hint: &str, download: &mut bool) -> Response {
    let pick = || rfd::FileDialog::new().add_filter("FASTA", &["fasta", "fa", "faa", "fas"]).add_filter("All files", &["*"]).pick_file();
    let mut r = path_field(ui, value, hint, pick);
    let d = ui.button("Download…").on_hover_text(
        "Download an organism's proteome from UniProt into a FASTA file: reviewed (Swiss-Prot), isoforms, \
         unreviewed (TrEMBL), and the iRT peptides and common contaminants if you like.",
    );
    if d.clicked() {
        *download = true;
    }
    r |= d;
    r
}

fn path_field(ui: &mut Ui, value: &mut String, hint: &str, pick: impl FnOnce() -> Option<PathBuf>) -> Response {
    let mut r = ui.add(TextEdit::singleline(value).hint_text(hint).desired_width(520.0));
    let browse = ui.button("Browse…");
    if browse.clicked() {
        if let Some(p) = pick() {
            *value = p.display().to_string();
        }
    }
    r |= browse;
    r
}

// ---------------------------------------------------------------------------
// Tabs

/// Files tab: two FASTA files for a crosslink search between them, e.g. two
/// complexes. Crosslinks only between a Database 1 and a Database 2 protein;
/// linear peptides in both, as one database. Returns the database whose
/// Download… was clicked.
fn crosslink_databases(ui: &mut Ui, s: &mut Settings) -> Option<databases::Target> {
    let (mut d1, mut d2) = (false, false);
    let accent = theme::accent(ui);
    egui::Frame::group(ui.style())
        .stroke(egui::Stroke::new(1.0_f32, accent.gamma_multiply(0.6)))
        .inner_margin(egui::Margin::same(10))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(theme::bold("Two-database crosslink search"));
                ui.label(
                    RichText::new(" FOR COMPLEX CROSSLINK SEARCHES ")
                        .small()
                        .strong()
                        .color(theme::on_accent(ui))
                        .background_color(accent),
                );
            });
            note(
                ui,
                "Crosslinks are searched only between a protein of Database 1 and a protein of Database 2 \
                 (e.g. two complexes, or a bait and its candidate partners). Crosslinks within either database, \
                 and loop-links, are not searched. Linear peptides are searched in both, as one database. Setting \
                 either file replaces the FASTA file above.",
            );
            grid(ui, "crosslink_databases", |ui| {
                row(
                    ui,
                    "Database 1",
                    "Proteins on one side of the crosslinks (e.g. complex 1). A protein in both files links to either side.",
                    |ui| fasta_field(ui, &mut s.database_1, "C:\\db\\complex1.fasta", &mut d1),
                );
                row(
                    ui,
                    "Database 2",
                    "Proteins on the other side of the crosslinks (e.g. complex 2).",
                    |ui| fasta_field(ui, &mut s.database_2, "C:\\db\\complex2.fasta", &mut d2),
                );
            });
            if s.two_databases() {
                ui.horizontal(|ui| {
                    if !s.crosslink.enabled {
                        ui.label(
                            RichText::new("Crosslinking is off (Crosslinking tab): the two files are searched as one FASTA.")
                                .color(Color32::from_rgb(220, 140, 30)),
                        );
                    }
                    if ui.small_button("clear both").on_hover_text("Search the FASTA file above instead.").clicked() {
                        s.database_1.clear();
                        s.database_2.clear();
                    }
                });
            }
        });
    if d1 {
        Some(databases::Target::Database1)
    } else if d2 {
        Some(databases::Target::Database2)
    } else {
        None
    }
}

const SPECTRA_TIP: &str = "Mass spectrometry runs to search.\n\
    • mzML / mzML.gz and MGF / MGF.gz: read directly\n\
    • Bruker timsTOF .d: add the .d FOLDER (\"Add Bruker .d folder…\")\n\
    • Thermo .raw: read directly by sage.exe; or, if set under Files > Programs, converted to \
    mzML with msconvert or ThermoRawFileParser before the search (needed for TMT signal-to-noise)\n\
    You can also drag files onto this window.";

impl SageGui {
    fn files_tab(&mut self, ui: &mut Ui) {
        heading(ui, "Protein database");
        // Database 1 / 2 set: the FASTA file is not searched
        let two = self.s.two_databases();
        let mut download = false;
        ui.add_enabled_ui(!two, |ui| {
            grid(ui, "fasta", |ui| {
                row(
                    ui,
                    "FASTA file",
                    "Protein sequences to search against, e.g. C:\\db\\human_uniprot_2026.fasta.\n\
                     Use a database WITHOUT decoys: Sage generates reversed decoys itself \
                     (Database tab > Generate decoys).\n\
                     Download… gets an organism's proteome from UniProt.",
                    |ui| fasta_field(ui, &mut self.s.fasta, "C:\\db\\proteome.fasta", &mut download),
                );
            });
        });
        if download {
            self.fasta_download.open(databases::Target::Fasta, &self.sage_exe, ui.ctx());
        }
        if two {
            note(ui, "Not searched: Database 1 and Database 2 below replace the FASTA file. Clear both to use it.");
        }
        ui.add_space(6.0);
        if let Some(target) = crosslink_databases(ui, &mut self.s) {
            self.fasta_download.open(target, &self.sage_exe, ui.ctx());
        }

        heading(ui, "Spectrum files");
        ui.horizontal(|ui| {
            if ui.button("Add files…").on_hover_text(SPECTRA_TIP).clicked() {
                if let Some(files) = rfd::FileDialog::new()
                    .add_filter("Spectra (mzML, MGF, Thermo RAW)", &["mzML", "mzml", "gz", "mgf", "raw"])
                    .add_filter("All files", &["*"])
                    .pick_files()
                {
                    for f in files {
                        let f = f.display().to_string();
                        if !self.s.spectra.contains(&f) {
                            self.s.spectra.push(f);
                        }
                    }
                }
            }
            if ui
                .button("Add Bruker .d folder…")
                .on_hover_text("Select one or more Bruker timsTOF acquisition folders ending in .d (e.g. sample_01.d).")
                .clicked()
            {
                if let Some(dirs) = rfd::FileDialog::new().pick_folders() {
                    for d in dirs {
                        let d = d.display().to_string();
                        if !self.s.spectra.contains(&d) {
                            self.s.spectra.push(d);
                        }
                    }
                }
            }
            if ui.button("Clear list").clicked() {
                self.s.spectra.clear();
            }
            ui.label(format!("{} file(s)", self.s.spectra.len()));
        });
        ui.add_space(4.0);
        if self.s.spectra.is_empty() {
            note(ui, "No files yet. Use the buttons above or drag files and .d folders onto the window.");
        }
        let mut remove = None;
        egui::Grid::new("spectra").num_columns(3).striped(true).show(ui, |ui| {
            for (i, f) in self.s.spectra.iter().enumerate() {
                if ui.small_button("✖").on_hover_text("Remove from the list").clicked() {
                    remove = Some(i);
                }
                let (kind, tip) = spectrum_kind(f);
                ui.label(RichText::new(kind).strong()).on_hover_text(tip);
                ui.label(f);
                ui.end_row();
            }
        });
        if let Some(i) = remove {
            self.s.spectra.remove(i);
        }

        heading(ui, "Results");
        grid(ui, "output", |ui| {
            row(
                ui,
                "Output folder",
                "Folder where Sage writes results.sage.tsv (PSMs), peptides.sage.tsv and \
                 proteins.sage.tsv (peptides at 1% FDR and their protein groups), results.json (the full settings \
                 used), quantification tables and, for crosslink searches, crosslinks.sage.tsv \
                 plus crosslinks_xiView.csv and crosslinks.mzid (for xiVIEW, PRIDE) and \
                 crosslinks_proXL.xml (for ProXL).\n\
                 Created if it does not exist. Example: C:\\results\\2026-11-01_hela",
                |ui| {
                    // dialogs open where the current output folder is, or its closest existing parent
                    let current = self.s.output_directory.clone();
                    let start = Path::new(&current)
                        .ancestors()
                        .find(|d| d.is_dir() && !d.as_os_str().is_empty())
                        .map(Path::to_path_buf);
                    let start2 = start.clone();
                    let mut r = path_field(ui, &mut self.s.output_directory, "C:\\results\\my_search", || {
                        let mut dialog = rfd::FileDialog::new().set_title("Choose the output folder");
                        if let Some(dir) = start {
                            dialog = dialog.set_directory(dir);
                        }
                        dialog.pick_folder()
                    });
                    // A Save dialog: go to the location, type the new folder's name, press Save
                    let new = ui.button("New folder…").on_hover_text(
                        "Create a new folder for the results: go to where it should be, type its name \
                         in 'File name' and press Save. The folder is created and selected.",
                    );
                    if new.clicked() {
                        let mut dialog = rfd::FileDialog::new()
                            .set_title("New output folder: go to its location, type the folder name, press Save")
                            .set_file_name("sage_results");
                        if let Some(dir) = start2 {
                            dialog = dialog.set_directory(dir);
                        }
                        if let Some(path) = dialog.save_file() {
                            match std::fs::create_dir_all(&path) {
                                Ok(()) => {
                                    self.s.output_directory = path.display().to_string();
                                    self.problems = vec![(false, format!("Created {}", path.display()))];
                                }
                                Err(e) => {
                                    self.problems = vec![(true, format!("Could not create {}: {e}", path.display()))]
                                }
                            }
                        }
                    }
                    r |= new;
                    r
                },
            );
            let out = self.s.output_directory.trim();
            if !out.is_empty() && !Path::new(out).is_dir() {
                ui.label("");
                ui.label(
                    RichText::new("This folder does not exist yet: it will be created when the search starts.")
                        .color(theme::muted(ui)),
                );
                ui.end_row();
            }
            let xl = self.s.crosslink.enabled;
            row(
                ui,
                "Parquet output",
                "Also write results as Apache Parquet (results.sage.parquet, lfq.parquet) for fast \
                 loading in Python/R. Not available for crosslink searches.",
                |ui| ui.add_enabled(!xl, egui::Checkbox::new(&mut self.parquet, "write .parquet files")),
            );
        });

        heading(ui, "Programs");
        grid(ui, "programs", |ui| {
            row(
                ui,
                "sage.exe",
                "The Sage search engine: the sage.exe released with this sage-gui. The one next to \
                 sage-gui.exe is always used when sage-gui starts (both are released in one folder, and \
                 built into target\\release); another one set here is used until sage-gui closes. sage-gui \
                 asks it its version and says so when it is missing, elsewhere or of another version.",
                |ui| {
                    path_field(ui, &mut self.sage_exe, "C:\\Tools\\sage\\sage.exe", || {
                        rfd::FileDialog::new().add_filter("Programs", &["exe"]).pick_file()
                    })
                },
            );
            // what is wrong with it, under its field
            let checks = self.sage_checks();
            if !checks.is_empty() {
                ui.label("");
                ui.vertical(|ui| {
                    for (is_error, message) in &checks {
                        let (icon, color) = if *is_error {
                            ("✖", theme::status_of(ui).bad)
                        } else {
                            ("ℹ", theme::status_of(ui).info)
                        };
                        ui.add(egui::Label::new(RichText::new(format!("{icon} {message}")).color(color)).wrap());
                    }
                });
                ui.end_row();
            }
            row(ui, "Thermo .raw files", RAW_TIP, |ui| {
                let r = ui.radio_value(&mut self.convert_raw, false, "read directly (sage.exe)");
                r | ui.radio_value(&mut self.convert_raw, true, "convert to mzML first")
            });
            if self.convert_raw {
                row(
                    ui,
                    "RAW converter",
                    "The program that converts Thermo .raw files to mzML before the search:\n\
                     • ProteoWizard msconvert.exe (found automatically if installed), run with vendor \
                     peak picking: --mzML --zlib --filter \"peakPicking vendor msLevel=1-\"\n\
                     • or ThermoRawFileParser.exe, run with -f 2 (indexed mzML), and -N (noise data) \
                     for TMT signal-to-noise",
                    |ui| {
                        let mut r = path_field(ui, &mut self.converter_exe, "C:\\Program Files\\ProteoWizard\\…\\msconvert.exe", || {
                            rfd::FileDialog::new().add_filter("Programs", &["exe"]).pick_file()
                        });
                        let find = ui.button("Find msconvert");
                        if find.clicked() {
                            if let Some(p) = runner::find_msconvert() {
                                self.converter_exe = p.display().to_string();
                            }
                        }
                        r |= find;
                        r
                    },
                );
            }
            row(
                ui,
                "Usage statistics",
                "When ticked, sage.exe sends Sage's developers (telemetry.lazear.org) an anonymous report \
                 after each search: the version, the database size, the numbers of files and spectra, the \
                 run time, whether LFQ, TMT or Parquet output is used, and the operating system, memory and \
                 CPU count. No file names, sequences, results or other settings. Off unless ticked \
                 (sage.exe --send-usage-statistics).",
                |ui| ui.checkbox(&mut self.telemetry, "send anonymous usage statistics to the Sage developers"),
            );
            row(ui, "New versions", NEW_VERSIONS_TIP, |ui| self.updates.choice_ui(ui));
        });

        self.resources(ui);
    }

    /// The Progress tab: steps, progress bar, log, and the report or error
    fn progress_tab(&mut self, ui: &mut Ui) {
        let Some(t) = &self.tracker else {
            heading(ui, "Search progress");
            note(ui, "No search has been run yet. Press ▶ Run search to start one; its progress appears here.");
            return;
        };
        let (ok, bad, warn) = (theme::status_of(ui).ok, theme::status_of(ui).bad, theme::status_of(ui).warn);
        let muted = theme::muted(ui);
        // Results folder to open in Annotator, once the tracker is no longer borrowed
        let mut annotate: Option<PathBuf> = None;
        let mut xiview_open: Option<PathBuf> = None;
        let xiview_ready = self.xiview_loading.is_none();
        let mut rawview_open: Option<PathBuf> = None;
        let rawview_ready = self.rawview_loading.is_none();
        let mut explorer_open: Option<PathBuf> = None;
        let explorer_ready = self.explorer_loading.is_none();
        let running = t.state == progress::State::Running;
        // keep clear of the scroll bar on the right
        ui.set_max_width(ui.available_width() - 20.0);

        heading(ui, "Search progress");
        ui.horizontal(|ui| {
            use theme::StepMark;
            let (mark, text, color) = match t.state {
                progress::State::Running => (StepMark::Running, format!("Running: {}", t.activity()), theme::accent(ui)),
                progress::State::Finished => (StepMark::Done, "Search finished successfully".to_string(), ok),
                progress::State::Failed => (
                    StepMark::Failed,
                    format!("Search failed: {}", t.diagnosis.as_ref().map_or("see below", |d| d.title.as_str())),
                    bad,
                ),
                progress::State::Cancelled => (StepMark::Cancelled, "Search cancelled".to_string(), muted),
            };
            theme::step_mark(ui, mark);
            ui.label(theme::bold(text).color(color));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(RichText::new(format!("elapsed {}", progress::format_duration(t.elapsed()))).color(muted));
            });
        });
        let fill = match t.state {
            progress::State::Running => theme::accent(ui),
            progress::State::Finished => ok,
            progress::State::Failed => bad,
            progress::State::Cancelled => muted,
        };
        let bar = ui.add(egui::ProgressBar::new(t.fraction()).fill(fill));
        // Percentage centred on the bar, dark brown on a pale backdrop so it reads
        // over every fill colour and over the empty track
        let brown = Color32::from_rgb(90, 38, 4);
        let galley = ui.painter().layout_no_wrap(
            format!("{:.0}%", 100.0 * t.fraction()),
            egui::FontId::proportional(14.0),
            brown,
        );
        let pos = bar.rect.center() - galley.size() / 2.0;
        let backdrop = egui::Rect::from_min_size(pos, galley.size()).expand2(egui::vec2(6.0, 0.0));
        ui.painter().rect_filled(backdrop, 4.0, Color32::from_white_alpha(190));
        ui.painter().galley(pos, galley, brown);
        if running {
            // keep the elapsed time and animation moving
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(250));
        }

        heading(ui, "Steps");
        egui::Grid::new("progress_steps").num_columns(3).spacing([12.0, 6.0]).show(ui, |ui| {
            for (i, stage) in t.stages.iter().enumerate() {
                let done = t.took[i].is_some() && (i < t.current || t.state == progress::State::Finished);
                let current = i == t.current && !done;
                use theme::StepMark;
                theme::step_mark(ui, match t.state {
                    _ if done => StepMark::Done,
                    progress::State::Running if current => StepMark::Running,
                    progress::State::Failed if current => StepMark::Failed,
                    progress::State::Cancelled if current => StepMark::Cancelled,
                    _ => StepMark::Pending,
                });
                let label = RichText::new(stage.label());
                ui.label(if done || current { label } else { label.color(muted) });
                let detail = match (stage, done) {
                    (progress::Stage::Search, _) if t.plan.files > 0 => {
                        format!("{} of {} files", t.linear_files_done.unwrap_or(t.files_done), t.plan.files)
                    }
                    (progress::Stage::XlSearch, _) if t.plan.files > 0 && t.linear_files_done.is_some() => {
                        format!("{} of {} files", t.files_done, t.plan.files)
                    }
                    (progress::Stage::Convert, _) => format!("{} of {} files", t.converted, t.plan.raw_files),
                    _ => String::new(),
                };
                let time = t.took[i].filter(|_| done).map(progress::format_duration).unwrap_or_default();
                let sep = if !detail.is_empty() && !time.is_empty() { "  ·  " } else { "" };
                ui.label(RichText::new(format!("{detail}{sep}{time}")).color(muted));
                ui.end_row();
            }
        });

        if t.state == progress::State::Failed {
            if let Some(d) = &t.diagnosis {
                heading(ui, "What went wrong");
                egui::Frame::group(ui.style())
                    .stroke(egui::Stroke::new(1.5_f32, bad))
                    .inner_margin(10.0)
                    .show(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(theme::bold(&d.title).color(bad).size(16.0));
                        ui.label(&d.cause);
                        ui.add_space(6.0);
                        ui.label(theme::bold("How to fix it"));
                        for fix in &d.fixes {
                            ui.label(format!("•  {fix}"));
                        }
                        if !d.evidence.is_empty() {
                            ui.add_space(6.0);
                            ui.label(theme::bold("Error message"));
                            for line in &d.evidence {
                                ui.label(RichText::new(line).monospace().size(12.0).color(muted));
                            }
                        }
                    });
            }
        }

        if t.state == progress::State::Finished {
            heading(ui, "Report");
            if t.identifications() == Some(0) {
                let hint = if t.plan.crosslink {
                    "No crosslinks were identified at 1% FDR. Check the reagent and its reactive residues, the \
                     precursor charge range (crosslinks are usually 3+ to 6+), the tolerances, and that the \
                     FASTA contains the crosslinked proteins."
                } else {
                    "No peptides were identified at 1% FDR. Check that the FASTA matches the sample's species, \
                     the enzyme, the precursor and fragment tolerances, the fixed modifications (e.g. \
                     carbamidomethyl C), and that the files contain MS2 spectra."
                };
                ui.label(RichText::new(format!("⚠ {hint}")).color(warn));
                ui.add_space(4.0);
            }
            for note in t.missing_exports() {
                ui.label(RichText::new(format!("ℹ {note}")).color(warn));
            }
            // Two columns of label / value pairs: the first half of the list on
            // the left, the second half on the right
            let half = t.metrics.len().div_ceil(2);
            egui::Grid::new("progress_metrics").num_columns(4).spacing([18.0, 6.0]).show(ui, |ui| {
                for i in 0..half {
                    for (label, value) in [t.metrics.get(i), t.metrics.get(i + half)].into_iter().flatten() {
                        ui.label(RichText::new(label).color(muted));
                        ui.label(RichText::new(value).strong());
                    }
                    ui.end_row();
                }
            });
            if !t.outputs.is_empty() {
                ui.add_space(6.0);
                ui.label(theme::bold("Output files"));
                let half = t.outputs.len().div_ceil(2);
                egui::Grid::new("progress_outputs").num_columns(4).spacing([18.0, 4.0]).show(ui, |ui| {
                    for i in 0..half {
                        for (path, size) in [t.outputs.get(i), t.outputs.get(i + half)].into_iter().flatten() {
                            ui.label(path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default())
                                .on_hover_text(path.display().to_string());
                            ui.label(RichText::new(human_size(*size)).color(muted));
                        }
                        ui.end_row();
                    }
                });
            }
            if self.figures.is_some() {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(
                        RichText::new(format!(
                            "writing the figures: mobiligrams to {}\\ (timsTOF), the crosslink plot to {}\\ and the FDR figures to {}\\ (crosslink searches)…",
                            viewer::mobiligram::FOLDER,
                            viewer::circos::FOLDER,
                            viewer::fdr::FOLDER
                        ))
                        .color(muted),
                    );
                });
            }
            let out = t.plan.output_dir.clone();
            ui.horizontal(|ui| {
                if ui.button("Open results folder").clicked() {
                    let _ = std::process::Command::new("explorer").arg(&out).spawn();
                }
                if ui.button("View spectra").on_hover_text(VIEW_TIP).clicked() {
                    annotate = Some(PathBuf::from(&out));
                }
                if Path::new(&out).join("crosslinks.sage.tsv").is_file()
                    && ui.add_enabled(xiview_ready, egui::Button::new("Open in xiVIEW")).on_hover_text(XIVIEW_TIP).clicked()
                {
                    xiview_open = Some(PathBuf::from(&out));
                }
                if Path::new(&out).join("results.json").is_file()
                    && ui
                        .add_enabled(rawview_ready, egui::Button::new("Open in raw data viewer"))
                        .on_hover_text(RAWVIEW_RESULTS_TIP)
                        .clicked()
                {
                    rawview_open = Some(PathBuf::from(&out));
                }
                if Path::new(&out).join("results.json").is_file()
                    && ui
                        .add_enabled(explorer_ready, egui::Button::new("Open results explorer"))
                        .on_hover_text(EXPLORER_TIP)
                        .clicked()
                {
                    explorer_open = Some(PathBuf::from(&out));
                }
            });
        }

        if !t.warnings.is_empty() && t.state != progress::State::Running {
            ui.add_space(6.0);
            egui::CollapsingHeader::new(RichText::new(format!("Warnings from Sage ({})", t.warnings.len())).color(warn))
                .id_salt("progress_warnings")
                .show(ui, |ui| {
                    for w in &t.warnings {
                        ui.label(format!("•  {w}"));
                    }
                });
        }

        if let Some(out) = annotate {
            self.view_spectra(&out);
        }
        if let Some(out) = xiview_open {
            self.open_xiview(&out);
        }
        if let Some(out) = rawview_open {
            self.open_rawview(Some(&out), None);
        }
        if let Some(out) = explorer_open {
            self.open_explorer(&out);
        }
    }

    /// CPU, RAM, GPU and vRAM used by XNova (sage-gui and the programs it
    /// started, such as sage.exe), right to left; the whole computer's figures
    /// are in the tooltips, and a figure turns red when the whole computer's
    /// is at 90% or more
    fn usage_meters(&self, ui: &mut Ui) {
        let Some(u) = self.usage.latest(ui.ctx()) else {
            ui.label(RichText::new("measuring usage\u{2026}").color(theme::muted(ui)));
            return;
        };
        let gb = |b: u64| b as f64 / system::GB;
        let size = |b: u64| {
            if b >= 1 << 30 {
                format!("{:.1} GB", gb(b))
            } else {
                format!("{:.0} MB", b as f64 / (1u64 << 20) as f64)
            }
        };
        let meter = |ui: &mut Ui, name: &str, value: Option<String>, alarm: bool, tip: String| {
            let value = match value {
                Some(v) => RichText::new(v).strong().color(if alarm {
                    theme::status_of(ui).bad
                } else {
                    ui.visuals().text_color()
                }),
                None => RichText::new("\u{2013}").color(theme::muted(ui)),
            };
            // right to left: value first, then its name
            let r = ui.label(value).on_hover_text(&tip);
            ui.label(RichText::new(name).color(theme::muted(ui))).on_hover_text(&tip);
            ui.add_space(10.0);
            r
        };
        let processes = match u.own_processes {
            0 | 1 => "sage-gui".to_string(),
            2 => "sage-gui and the program it started (sage.exe)".to_string(),
            n => format!("sage-gui and the {} programs it started, such as sage.exe", n - 1),
        };
        let main = u.main_gpu().filter(|g| g.vram_total >= 512 << 20).or(u.main_gpu());
        let dedicated = main.filter(|g| g.vram_total >= 512 << 20);
        meter(
            ui,
            "vRAM",
            dedicated.map(|g| size(g.own_vram)),
            dedicated.and_then(|g| g.vram_pct()).is_some_and(|p| p >= 90.0),
            match dedicated {
                Some(g) => format!(
                    "{}: XNova uses {} of its {:.1} GB of dedicated video memory ({:.0}%).\n\
                     Whole computer: {:.1} GB in use ({:.0}%).",
                    g.name,
                    size(g.own_vram),
                    gb(g.vram_total),
                    g.own_vram_pct().unwrap_or(0.0),
                    gb(g.vram_used),
                    g.vram_pct().unwrap_or(0.0)
                ),
                None => "No graphics card with its own video memory.".into(),
            },
        );
        let all_gpus = u
            .gpus
            .iter()
            .map(|g| format!("{}: XNova {:.0}% busy, whole computer {:.0}%", g.name, g.own_util, g.util))
            .collect::<Vec<_>>()
            .join("\n");
        meter(
            ui,
            "GPU",
            main.map(|g| format!("{:.0}%", g.own_util)),
            main.is_some_and(|g| g.util >= 90.0),
            format!(
                "How busy XNova keeps the graphics card: its busiest engine type, as in Task Manager's GPU column.\n{all_gpus}"
            ),
        );
        meter(
            ui,
            "RAM",
            Some(size(u.own_ram)),
            u.ram_pct() >= 90.0,
            format!(
                "Memory XNova holds in RAM (the working sets of {processes}): {} of {:.1} GB ({:.0}%).\n\
                 Whole computer: {:.1} GB in use ({:.0}%).",
                size(u.own_ram),
                gb(u.ram_total),
                u.own_ram_pct(),
                gb(u.ram_used),
                u.ram_pct()
            ),
        );
        meter(
            ui,
            "CPU",
            Some(format!("{:.0}%", u.own_cpu)),
            u.cpu >= 90.0,
            format!(
                "Processor use of {processes}, as a share of the computer's {} logical CPUs \
                 (as in Task Manager's CPU column).\nWhole computer: {:.0}%.",
                system::cpu_threads(),
                u.cpu
            ),
        );
        ui.label(RichText::new("XNova").strong().color(theme::muted(ui))).on_hover_text(format!(
            "The resources XNova is using: {processes}. Hover a figure for the whole computer's."
        ));
    }

    /// The search log, in a panel along the bottom of the Progress tab whose
    /// top edge can be dragged to show more or fewer lines
    fn progress_log(&mut self, ctx: &egui::Context) {
        let Some(job) = &self.job else { return };
        let log = job.log.lock().unwrap().clone();
        let (warnings, errors) = logview::problems(&log);
        let rows = logview::rows(&log);
        let time = self.log_time;
        let width = logview::time_width(&log, time);
        let out_dir = self.tracker.as_ref().map(|t| t.plan.output_dir.clone());
        let mut chosen = time;
        let mut save = false;
        let st = theme::status(ctx.style().visuals.dark_mode);
        let plural = |n: usize, what: &str| format!("{n} {what}{}", if n == 1 { "" } else { "s" });
        let max = ctx.screen_rect().height() * 0.8;
        egui::TopBottomPanel::bottom("progress_log")
            .resizable(true)
            .default_height(260.0)
            .height_range(90.0..=max)
            .show(ctx, |ui| {
                // grip on the draggable top edge
                let top = ui.max_rect().top() - 3.0;
                let x = ui.max_rect().center().x;
                ui.painter().line_segment(
                    [egui::pos2(x - 22.0, top), egui::pos2(x + 22.0, top)],
                    egui::Stroke::new(3.0_f32, theme::muted(ui)),
                );
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Log").size(17.0).color(theme::accent(ui)));
                    ui.label(RichText::new(plural(log.lines.len(), "line")).color(theme::muted(ui)));
                    if errors > 0 {
                        ui.label(RichText::new(format!("\u{2716} {}", plural(errors, "error"))).color(st.bad));
                    }
                    if warnings > 0 {
                        ui.label(RichText::new(format!("\u{26A0} {}", plural(warnings, "warning"))).color(st.warn));
                    }
                    egui::ComboBox::from_id_salt("log_time")
                        .selected_text(time.label())
                        .show_ui(ui, |ui| {
                            for t in logview::TimeShown::ALL {
                                ui.selectable_value(&mut chosen, t, t.label());
                            }
                        })
                        .response
                        .on_hover_text(
                            "What stands before each line: the time of day, or the date and time, as your \
                             Windows writes them (Settings > Time & language > Language & region), the time \
                             since the search began, or nothing. A line with the date begins each day.",
                        );
                    if ui.small_button("Copy log").on_hover_text("Copy the whole log, e.g. to report a problem.").clicked() {
                        ui.ctx().copy_text(logview::text(&log, time));
                    }
                    if ui
                        .small_button("Save log\u{2026}")
                        .on_hover_text(
                            "Save the log as a text file. It is also saved next to the results when the search \
                             ends (xnova_log_<date>_<time>.txt).",
                        )
                        .clicked()
                    {
                        save = true;
                    }
                    ui.label(RichText::new("drag the top edge to resize").color(theme::muted(ui)).size(12.0));
                });
                let row_height = ui.text_style_height(&egui::TextStyle::Monospace);
                egui::Frame::group(ui.style()).show(ui, |ui| {
                    egui::ScrollArea::both()
                        .id_salt("progress_log")
                        .auto_shrink([false, false])
                        .stick_to_bottom(true)
                        .show_rows(ui, row_height, rows.len(), |ui, range| {
                            for row in &rows[range] {
                                let (text, color) = match *row {
                                    logview::Row::Day(i) => (logview::day_text(&log.stamps[i], false), theme::accent(ui)),
                                    logview::Row::Line(i) => {
                                        let (kind, message) = logview::parse(&log.lines[i]);
                                        let color = match kind {
                                            logview::Kind::Error => st.bad,
                                            logview::Kind::Warn => st.warn,
                                            logview::Kind::Banner => theme::accent(ui),
                                            logview::Kind::Progress | logview::Kind::Note | logview::Kind::Debug => {
                                                theme::muted(ui)
                                            }
                                            logview::Kind::Info | logview::Kind::Plain => ui.visuals().text_color(),
                                        };
                                        let stamp = if time == logview::TimeShown::None {
                                            String::new()
                                        } else {
                                            format!("{:>width$}  ", time.text(&log.stamps[i]))
                                        };
                                        (format!("{stamp}{}{message}", logview::marker(kind)), color)
                                    }
                                };
                                // one row per line (show_rows needs equal heights): scroll, don't wrap
                                ui.add(egui::Label::new(RichText::new(text).monospace().size(12.0).color(color)).extend());
                            }
                        });
                });
            });
        self.log_time = chosen;
        if save {
            let name = log
                .stamps
                .first()
                .map(|s| format!("xnova_log_{}.txt", s.file_stamp()))
                .unwrap_or_else(|| "xnova_log.txt".into());
            let mut dialog = rfd::FileDialog::new()
                .set_title("Save the log")
                .set_file_name(name)
                .add_filter("Text", &["txt"]);
            if let Some(dir) = out_dir.filter(|d| d.is_dir()) {
                dialog = dialog.set_directory(dir);
            }
            if let Some(path) = dialog.save_file() {
                if let Err(e) = std::fs::write(&path, logview::text(&log, self.log_time.with_clock())) {
                    self.problems.push((true, format!("Could not save the log to {}: {e}", path.display())));
                }
            }
        }
    }

    /// CPU threads, RAM cap and GPUs available to sage.exe
    fn resources(&mut self, ui: &mut Ui) {
        // Re-check GPU support whenever sage.exe changes
        if self.probed_sage != self.sage_exe {
            self.probed_sage = self.sage_exe.clone();
            self.gpu_support = None;
            self.gpu_probe = Some(system::probe_in_background(Path::new(&self.sage_exe), ui.ctx()));
        }
        if let Some(Ok(support)) = self.gpu_probe.as_ref().map(|rx| rx.try_recv()) {
            self.gpu_support = Some(support);
            self.gpu_probe = None;
        }

        heading(ui, "Resources");
        let cpus = system::cpu_threads();
        let total_gb = system::total_ram().map(|b| b as f64 / system::GB);
        grid(ui, "resources", |ui| {
            let tip = format!(
                "Maximum CPU threads sage.exe may use (passed as --threads). This computer has {cpus}. \
                 Fewer threads leave the computer responsive for other work; searches take longer."
            );
            row(ui, "CPU threads", &tip, |ui| {
                let r = theme::number(ui, &mut self.threads, 1..=cpus, 1.0, |d| d);
                ui.label(RichText::new(format!("of {cpus}")).color(theme::muted(ui)));
                let all = ui.add_enabled(self.threads != cpus, egui::Button::new("Use all").small());
                if all.clicked() {
                    self.threads = cpus;
                }
                r | all
            });
            let installed = total_gb.map(|g| format!("{g:.1} GB")).unwrap_or("unknown".into());
            let tip = format!(
                "Most memory sage.exe may use, in GB. 0 = no limit (all available). Installed: {installed}.\n\
                 Enforced by Windows: if the search needs more, sage.exe is stopped with a \"ran out of memory\" \
                 message instead of slowing the whole computer down. Large databases, many variable \
                 modifications, crosslink searches and many files at once need the most memory."
            );
            row(ui, "Max RAM", &tip, |ui| {
                let max = total_gb.unwrap_or(1024.0).ceil();
                let r = theme::number(ui, &mut self.max_ram_gb, 0.0..=max, 1.0, |d| d.max_decimals(1).suffix(" GB"));
                let text = match (self.max_ram_gb > 0.0, total_gb) {
                    (false, Some(t)) => format!("0 = all available ({t:.1} GB installed)"),
                    (false, None) => "0 = all available".into(),
                    (true, Some(t)) => format!("of {t:.1} GB installed"),
                    (true, None) => String::new(),
                };
                ui.label(RichText::new(text).color(theme::muted(ui)));
                r
            });
            row(
                ui,
                "Memory allocator",
                "How sage.exe takes and gives back memory (--allocator). mimalloc keeps reading Bruker timsTOF \
                 files fast all through a search: in Windows' own allocator, reading slows down as the search goes \
                 on when many CPU threads read at once (a 1.9 GB file read eight times: 3 s the first time, 17 s \
                 the eighth, against 3 s every time with mimalloc). The results are the same with either.",
                |ui| {
                    let a = ui.radio_value(&mut self.mimalloc, true, "mimalloc (recommended)");
                    let b = ui.radio_value(&mut self.mimalloc, false, "Windows (system)");
                    a | b
                },
            );
            row(
                ui,
                "Log detail",
                "How much sage.exe writes to the log (Progress tab). Normal: what it is doing and what it has \
                 found, with a progress line every 15 s on a long step. Verbose (the default): its detail messages \
                 too, e.g. each spectrum file with its size (SAGE_LOG=error,sage=debug). Takes effect at the next \
                 search.",
                |ui| {
                    let a = ui.radio_value(&mut self.verbose_log, false, "Normal");
                    let b = ui.radio_value(&mut self.verbose_log, true, "Verbose");
                    a | b
                },
            );
            row(ui, "Database size", "Count the peptides and fragments the search would index, and the memory \
                they take, without searching (sage.exe --estimate on the current settings). Variable modifications, \
                missed cleavages, semi-enzymatic digestion, SILAC channels and the FASTA size decide it. The spectra \
                and, for crosslink searches, the candidate pairs need memory on top.", |ui| {
                if let Some(rx) = &self.estimate {
                    if let Ok(result) = rx.try_recv() {
                        self.estimate_text = Some(result);
                        self.estimate = None;
                    }
                }
                let busy = self.estimate.is_some();
                let button = ui.add_enabled(!busy, egui::Button::new("Estimate"));
                if button.clicked() {
                    let config = std::env::temp_dir().join(format!("xnova_estimate_{}.json", std::process::id()));
                    let text = serde_json::to_string_pretty(&self.s.to_json(&self.s.spectra)).unwrap_or_default();
                    match std::fs::write(&config, text) {
                        Err(e) => self.estimate_text = Some(Err(format!("could not write {}: {e}", config.display()))),
                        Ok(()) => {
                            let (tx, rx) = std::sync::mpsc::channel();
                            let (sage, ctx) = (PathBuf::from(&self.sage_exe), ui.ctx().clone());
                            std::thread::spawn(move || {
                                let _ = tx.send(system::estimate_database(&sage, &config));
                                let _ = std::fs::remove_file(&config);
                                ctx.request_repaint();
                            });
                            self.estimate = Some(rx);
                            self.estimate_text = None;
                        }
                    }
                }
                if busy {
                    ui.spinner();
                    ui.label(RichText::new("counting…").color(theme::muted(ui)));
                }
                button
            });
            if let Some(result) = &self.estimate_text {
                ui.label("");
                match result {
                    Ok(text) => ui.label(RichText::new(text).monospace().size(12.0)),
                    Err(e) => ui.label(RichText::new(format!("✖ {e}")).color(theme::status_of(ui).bad)),
                };
                ui.end_row();
            }
            // one line per adapter: the list and its label are cells of their
            // own, top-aligned (`row` centres a single line, and a list in it
            // spilled into the next row)
            let tip = "Graphics adapters Windows reports, with their dedicated video memory (vRAM). \
                Integrated graphics have no vRAM of their own and borrow system RAM.";
            ui.vertical(|ui| ui.label(RichText::new("GPU").color(theme::muted(ui))).on_hover_text(tip));
            ui.vertical(|ui| {
                if self.gpus.is_empty() {
                    ui.label(RichText::new("none found").color(theme::muted(ui)));
                }
                for gpu in &self.gpus {
                    let memory = if gpu.vram >= 512 << 20 {
                        format!("{:.1} GB vRAM", gpu.vram as f64 / system::GB)
                    } else {
                        format!("integrated, shares up to {:.1} GB of system RAM", gpu.shared as f64 / system::GB)
                    };
                    ui.horizontal(|ui| {
                        ui.label(&gpu.name).on_hover_text(tip);
                        ui.label(RichText::new(memory).color(theme::muted(ui))).on_hover_text(tip);
                    });
                }
            });
            ui.end_row();
            row(ui, "GPU support", "Whether this sage.exe can use a GPU. Only the gpu / auto backend of \
                non-cleavable crosslink searches uses one (Crosslinking tab); everything else runs on the CPU.\n\
                It needs a sage.exe with GPU support (included by default: cargo build --release -p sage-cli), and a Vulkan or \
                DirectX 12 graphics driver.", |ui| {
                let (ok, warn) = (theme::status_of(ui).ok, theme::status_of(ui).warn);
                let r = match &self.gpu_support {
                    None => {
                        ui.spinner();
                        ui.label(RichText::new("checking sage.exe…").color(theme::muted(ui)))
                    }
                    Some(system::GpuSupport::Yes(adapters)) => {
                        // hardware adapters only, each name once (it may appear per backend)
                        let mut names: Vec<&str> = Vec::new();
                        for name in adapters
                            .iter()
                            .filter(|a| !a.ends_with("| Cpu"))
                            .map(|a| a.split(" | ").next().unwrap_or(a))
                        {
                            if !names.contains(&name) {
                                names.push(name);
                            }
                        }
                        if names.is_empty() {
                            ui.label(
                                RichText::new("✖ sage.exe has GPU support, but no Vulkan / DirectX 12 GPU is usable \
                                    (update the graphics driver)")
                                    .color(warn),
                            )
                        } else {
                            ui.label(RichText::new(format!("✔ ready: sage.exe can use {}", names.join(", "))).color(ok))
                        }
                    }
                    Some(system::GpuSupport::No) => ui.label(
                        RichText::new("✖ this sage.exe was built without GPU support (rebuild it: cargo build --release -p sage-cli)")
                            .color(warn),
                    ),
                    Some(system::GpuSupport::Unknown(why)) => ui.label(RichText::new(format!("? {why}")).color(warn)),
                };
                let again = ui.add_enabled(self.gpu_probe.is_none(), egui::Button::new("Check again").small());
                if again.clicked() {
                    self.probed_sage.clear();
                    self.gpus = system::gpus();
                }
                r | again
            });
            row(ui, "GPU to search on", "The GPU of the gpu / auto backend of non-cleavable crosslink searches (Crosslinking tab), \
                for a computer with more than one. Automatic: the one the graphics driver ranks fastest, which need \
                not be the fastest card (with a small display card next to a large one, it may be the small one); the \
                log names the GPU used. The choice belongs to this computer, not to the search settings: sage-gui \
                keeps it and passes it to sage.exe as --gpu.", |ui| {
                let listed = match &self.gpu_support {
                    Some(system::GpuSupport::Yes(adapters)) => gpu_choices(adapters),
                    _ => Vec::new(),
                };
                let shown = if self.gpu_device.is_empty() {
                    AUTO_GPU.to_string()
                } else {
                    listed
                        .iter()
                        .find(|(value, _)| *value == self.gpu_device)
                        .map(|(_, label)| label.clone())
                        .unwrap_or_else(|| format!("{} (not found on this computer)", self.gpu_device))
                };
                ComboBox::from_id_salt("gpu_device")
                    .selected_text(shown)
                    .width(340.0)
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.gpu_device, String::new(), AUTO_GPU);
                        for (value, label) in listed {
                            ui.selectable_value(&mut self.gpu_device, value, label);
                        }
                    })
                    .response
            });
        });
    }
}

/// Thermo .raw files: read directly, or converted first
const RAW_TIP: &str = "How Thermo .raw files are searched.\n\
    • Read directly (default): sage.exe reads each scan's centroid peaks with a built-in reader \
    (sage-plus-raw, pure Rust; no Thermo software or converter needed). Precursors are Thermo's \
    monoisotopic m/z, spectrum ids are the native ids msconvert writes, and results read the same \
    as those of a converted mzML.\n\
    • Convert to mzML first: msconvert or ThermoRawFileParser converts each file into \
    <output>\\converted_mzML before the search (converted files are reused). Needed for TMT \
    signal-to-noise, which divides reporter intensities by the noise arrays ThermoRawFileParser \
    writes; also a fallback for files the built-in reader cannot decode, or to match an existing \
    mzML pipeline.";

fn spectrum_kind(path: &str) -> (&'static str, &'static str) {
    let lower = path.to_ascii_lowercase();
    let trimmed = lower.trim_end_matches(['\\', '/']);
    if trimmed.ends_with(".d") {
        ("Bruker .d", "Bruker timsTOF folder, read directly")
    } else if Settings::is_thermo_raw(path) {
        ("Thermo RAW", "Read directly by sage.exe, or converted to mzML first if set under Files > Programs")
    } else if lower.ends_with(".mzml") || lower.ends_with(".mzml.gz") {
        ("mzML", "Read directly")
    } else if lower.ends_with(".mgf") || lower.ends_with(".mgf.gz") {
        ("MGF", "Read directly")
    } else if Path::new(path).is_dir() {
        ("Folder?", "Sage reads folders only if they are Bruker .d acquisitions")
    } else {
        ("Unknown", "Sage reads mzML, MGF and Bruker .d data; this file may not be readable")
    }
}

fn database_tab(ui: &mut Ui, s: &mut Settings) {
    heading(ui, "Enzyme");
    note(ui, "Tick one or more enzymes. Several enzymes are searched as a co-digestion: peptides are cut \
        wherever any of them cleaves (e.g. trypsin + Asp-N, trypsin + Lys-C).");
    ui.checkbox(&mut s.nonspecific, "Non-specific search (no enzyme)")
        .on_hover_text("Consider every peptide bond as a cleavage site, e.g. for immunopeptidomics or \
            endogenous peptides. The database becomes very large: use a narrow peptide length range \
            (e.g. 8 to 12) and expect long searches. Missed cleavages do not apply.");
    ui.add_space(4.0);
    ui.add_enabled_ui(!s.nonspecific, |ui| {
        egui::Grid::new("proteases").num_columns(3).spacing([24.0, 6.0]).show(ui, |ui| {
            for (i, p) in settings::PROTEASES.iter().enumerate() {
                let mut on = s.enzymes.iter().any(|n| n == p.name);
                let side = if p.c_terminal { "after" } else { "before" };
                let restrict = if p.restrict.is_empty() {
                    String::new()
                } else {
                    format!(", not before {}", p.restrict)
                };
                let tip = format!("{}\nRule: cut {side} {}{restrict}.", p.help, p.cleave_at);
                if ui.checkbox(&mut on, p.label).on_hover_text(tip).changed() {
                    if on {
                        s.enzymes.push(p.name.into());
                        // keep the list in the displayed order
                        s.enzymes.sort_by_key(|n| settings::PROTEASES.iter().position(|x| x.name == n));
                    } else {
                        s.enzymes.retain(|n| n != p.name);
                    }
                }
                if i % 3 == 2 {
                    ui.end_row();
                }
            }
        });

        ui.add_space(6.0);
        let mut remove = None;
        if !s.custom_enzymes.is_empty() {
            egui::Grid::new("custom_enzymes").num_columns(4).spacing([12.0, 6.0]).show(ui, |ui| {
                ui.label(theme::bold("Cleave at")).on_hover_text("Residues at which this enzyme cuts, e.g. DE for Glu-C in phosphate buffer.");
                ui.label(theme::bold("Not before")).on_hover_text("Do not cut when the next residue is one of these, e.g. P. Leave empty for none.");
                ui.label(theme::bold("Side")).on_hover_text("After the residue (C-terminal, like trypsin) or before it (N-terminal, like Asp-N).");
                ui.label("");
                ui.end_row();
                for (i, rule) in s.custom_enzymes.iter_mut().enumerate() {
                    ui.add(TextEdit::singleline(&mut rule.cleave_at).desired_width(90.0))
                        .on_hover_text("One-letter codes, e.g. DE");
                    ui.add(TextEdit::singleline(&mut rule.restrict).desired_width(70.0))
                        .on_hover_text("One-letter codes, e.g. P");
                    ComboBox::from_id_salt(("side", i))
                        .selected_text(if rule.c_terminal { "after (C-term)" } else { "before (N-term)" })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut rule.c_terminal, true, "after (C-term)");
                            ui.selectable_value(&mut rule.c_terminal, false, "before (N-term)");
                        });
                    if ui.small_button("✖").on_hover_text("Remove this rule").clicked() {
                        remove = Some(i);
                    }
                    ui.end_row();
                }
            });
        }
        if let Some(i) = remove {
            s.custom_enzymes.remove(i);
        }
        if ui
            .button("Add custom enzyme rule")
            .on_hover_text("For an enzyme not in the list: the residues it cleaves at, residues that stop it when they \
                come next, and the side. Examples: Glu-C in phosphate buffer = cleave at DE, not before P, after; \
                Asp-N in ammonium bicarbonate = cleave at DE, before; pepsin, simplified = cleave at FL, after.")
            .clicked()
        {
            s.custom_enzymes.push(settings::EnzymeRule {
                cleave_at: "DE".into(),
                restrict: "P".into(),
                c_terminal: true,
            });
        }
    });
    ui.add_space(6.0);

    grid(ui, "enzyme", |ui| {
        row(ui, "Missed cleavages", "Maximum number of internal cleavage sites a peptide may contain.\n\
            Typical: 2 for trypsin. Crosslink searches need at least 1 (a crosslinked lysine is not cleaved).\n\
            Sage's own default when the field is absent is 0.", |ui| num(ui, &mut s.missed_cleavages, 0..=10, 1.0));
        row(ui, "Peptide length", "Shortest and longest peptide (amino acids) to search. Typical: 7 to 50.", |ui| {
            let r = theme::number(ui, &mut s.min_len, 1..=100, 1.0, |d| d.prefix("min "));
            r | theme::number(ui, &mut s.max_len, 1..=200, 1.0, |d| d.prefix("max "))
        });
        row(ui, "Semi-enzymatic", "Also allow peptides with only one enzymatic end. Finds in-source fragments \
            and degradation products, but the database grows ~10x and searches get slower.",
            |ui| ui.checkbox(&mut s.semi_enzymatic, "semi-specific digestion"));
        row(ui, "Initiator methionine", "Methionine aminopeptidase removes a protein's initiator Met when the \
            second residue is small (G, A, S, T, C, P or V). With this on, each such protein is also digested \
            without its Met: the peptides starting at residue 2 are added as protein N-terminal, so protein \
            N-terminal modifications (e.g. acetylation) and crosslinks to the protein N-terminus apply to them. \
            The unclipped peptides stay, as clipping is often incomplete. Decoys are made the same way. \
            Recommended, especially with protein N-terminal acetylation searched.",
            |ui| ui.checkbox(&mut s.clip_n_term_met, "also search proteins without their initiator Met"));
    });

    heading(ui, "Precursor charge states");
    note(ui, "Used by linear and crosslink searches alike.");
    grid(ui, "charges", |ui| {
        row(ui, "Precursor charge", CHARGE_TIP, |ui| {
            let r = charge_range(ui, &mut s.precursor_charge);
            let presets = [((2, 4), "Linear: 2+ to 4+"), ((3, 6), "Crosslinks: 3+ to 6+")];
            presets.into_iter().fold(r, |r, (z, label)| {
                let b = ui
                    .add_enabled(s.precursor_charge != z, egui::Button::new(label).small())
                    .on_hover_text("Typical range for this kind of search.");
                if b.clicked() {
                    s.precursor_charge = z;
                }
                r | b
            })
        });
        row(ui, "Override charge", "Ignore the charge state in the file and always try the range above.",
            |ui| ui.checkbox(&mut s.override_precursor_charge, "always use the charge range"));
    });

    heading(ui, "Peptides & fragments");
    grid(ui, "peptides", |ui| {
        row(ui, "Minimum peptide mass", "Lightest peptide (monoisotopic, Da) to search.\n\
            Unset = Sage's choice: 500 Da, or 350 Da for crosslink searches so small partner peptides are kept.",
            |ui| optional(ui, &mut s.peptide_min_mass, 500.0, "automatic (500 Da; 350 Da for crosslinks)", 0.0..=10000.0, 50.0));
        row(ui, "Maximum peptide mass", "Heaviest peptide (monoisotopic, Da) to search. Default 5000.",
            |ui| theme::number(ui, &mut s.peptide_max_mass, 100.0..=20000.0, 100.0, |d| d.suffix(" Da")));
        row(ui, "Fragment ion types", "Ion series that are matched in MS2 spectra.\n\
            • CID/HCD: b and y (default)\n• ETD/ECD: c and z (or z_radical)\n• EThcD: b, y, c, z",
            |ui| {
                let mut r = ui.label("");
                for (i, name) in settings::ION_KINDS.iter().enumerate() {
                    r |= ui.checkbox(&mut s.ion_kinds[i], *name);
                }
                r
            });
        row(ui, "Minimum ion index", "Skip the first N ions of each series: 2 (default) ignores b1/y1, \
            which are rarely observed and match noise easily.", |ui| num(ui, &mut s.min_ion_index, 0..=10, 1.0));
    });

    heading(ui, "Decoys & indexing");
    grid(ui, "decoys", |ui| {
        row(ui, "Generate decoys", "Add reversed decoy sequences for target-decoy FDR estimation. \
            Turn off only if your FASTA already contains decoys (then set the decoy tag to match them).",
            |ui| ui.checkbox(&mut s.generate_decoys, "generate reversed decoys"));
        row(ui, "Decoy tag", "Prefix marking decoy protein accessions. Default rev_ (e.g. rev_sp|P12345|…).",
            |ui| ui.add(TextEdit::singleline(&mut s.decoy_tag).desired_width(120.0)));
        row(ui, "Bucket size", "Internal fragment-index tuning (rounded up to a power of two). \
            Default 8192; larger values (e.g. 32768) can be faster for wide precursor windows / open searches.",
            |ui| num(ui, &mut s.bucket_size, 1024..=1_048_576, 1024.0));
        row(ui, "Prefilter database", "For very large databases (e.g. metaproteomics): first find peptides \
            that match at all, then search only those. Lowers memory use. Not allowed for crosslink searches.",
            |ui| ui.checkbox(&mut s.prefilter, "prefilter in chunks"));
        if s.prefilter {
            row(ui, "Prefilter chunk size", "Number of protein sequences per prefilter chunk. 0 = automatic.",
                |ui| num(ui, &mut s.prefilter_chunk_size, 0..=10_000_000, 10_000.0));
            row(ui, "Low-memory prefilter", "Use as little memory as possible during prefiltering, at some cost in speed.",
                |ui| ui.checkbox(&mut s.prefilter_low_memory, "low memory"));
        }
    });
    labelled_proteins(ui, s);
}

thread_local! {
    /// The proteins of the FASTA file(s) last shown: (each path with its
    /// modification time, proteins)
    static FASTA_PROTEINS: std::cell::RefCell<Option<(Vec<(String, Option<std::time::SystemTime>)>, std::rc::Rc<Vec<(String, String)>>)>> =
        const { std::cell::RefCell::new(None) };
}

/// The proteins of the FASTA file(s), read again only when a file changes;
/// a protein in several files once
fn fasta_proteins(files: &[&str]) -> Option<std::rc::Rc<Vec<(String, String)>>> {
    let key: Vec<(String, Option<std::time::SystemTime>)> = files
        .iter()
        .map(|f| (f.to_string(), std::fs::metadata(f).and_then(|m| m.modified()).ok()))
        .collect();
    FASTA_PROTEINS.with(|cache| {
        let mut cache = cache.borrow_mut();
        if let Some((k, proteins)) = cache.as_ref() {
            if *k == key {
                return Some(proteins.clone());
            }
        }
        let mut all: Vec<(String, String)> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for f in files {
            for p in settings::fasta_proteins(f)? {
                if seen.insert(p.0.clone()) {
                    all.push(p);
                }
            }
        }
        let proteins = std::rc::Rc::new(all);
        *cache = Some((key, proteins.clone()));
        Some(proteins)
    })
}

/// Proteins of the FASTA expressed in 15N and/or 13C media: pick each one's
/// label from the list
fn labelled_proteins(ui: &mut Ui, s: &mut Settings) {
    use sage_core::labelled::Isotope;
    heading(ui, "Isotope-labelled proteins");
    note(ui, "Proteins expressed in 15N and/or 13C media, every nitrogen and/or carbon atom heavy. Their peptides \
        are searched labelled (in linear and crosslink searches); the labels do not count towards the variable \
        modification limit, and a labelled residue keeps its fixed or variable modifications and still crosslinks.");
    let label_text = |l: Option<Isotope>| match l {
        None => "unlabelled",
        Some(Isotope::N15) => "15N",
        Some(Isotope::C13) => "13C",
        Some(Isotope::C13N15) => "13C + 15N",
    };
    let files = s.fasta_files();
    // one FASTA, or both crosslink databases
    let Some(proteins) = (!files.is_empty()).then(|| fasta_proteins(&files)).flatten() else {
        note(ui, "Select a FASTA file (Files tab) to pick proteins from it.");
        return;
    };
    // one protein: its label, accession and name
    let protein_row = |ui: &mut Ui, s: &mut Settings, salt: &str, accession: &str, name: &str| {
        ui.horizontal(|ui| {
            let mut label = s.labelled_proteins.get(accession).copied();
            let before = label;
            ComboBox::from_id_salt((salt, accession))
                .selected_text(label_text(label))
                .width(110.0)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut label, None, label_text(None));
                    for i in Isotope::ALL {
                        ui.selectable_value(&mut label, Some(i), label_text(Some(i)));
                    }
                });
            if label != before {
                match label {
                    Some(l) => {
                        s.labelled_proteins.insert(accession.to_string(), l);
                    }
                    None => {
                        s.labelled_proteins.remove(accession);
                    }
                }
            }
            let text = RichText::new(accession).monospace();
            ui.label(if label.is_some() { text.strong() } else { text });
            ui.label(RichText::new(name).color(theme::muted(ui)));
        });
    };
    let row_height = ui.spacing().interact_size.y + 6.0;

    // the chosen proteins, always shown (a protein may be named by a part of
    // its accession, e.g. in a configuration file)
    let chosen: Vec<(String, String)> = s
        .labelled_proteins
        .keys()
        .map(|k| {
            let name = proteins
                .iter()
                .find(|(a, _)| a == k || a.split('|').skip(1).any(|p| p == k))
                .map(|(_, n)| n.clone())
                .unwrap_or_default();
            (k.clone(), name)
        })
        .collect();
    if !chosen.is_empty() {
        egui::ScrollArea::vertical()
            .id_salt("labelled_proteins_chosen")
            .max_height(160.0)
            .auto_shrink([false, true])
            .show_rows(ui, row_height, chosen.len(), |ui, rows| {
                for (accession, name) in &chosen[rows] {
                    protein_row(ui, s, "labelled_chosen", accession, name);
                }
            });
        ui.add_space(4.0);
    }
    ui.horizontal(|ui| {
        let n = s.labelled_proteins.len();
        ui.label(theme::bold(format!("{n} labelled")));
        ui.add_enabled(n > 0, egui::Checkbox::new(&mut s.include_unlabelled, "also search them unlabelled"))
            .on_hover_text("On: the labelled proteins are searched both labelled and unlabelled (e.g. a labelled \
                protein mixed with its unlabelled form). Off: labelled only. Peptides they share with other proteins \
                are searched unlabelled for those.");
        if n > 0 && ui.small_button("clear").clicked() {
            s.labelled_proteins.clear();
        }
    });

    // every protein of the FASTA, hidden until opened: a large FASTA would
    // otherwise fill the tab
    egui::CollapsingHeader::new(format!("Choose proteins ({} in the FASTA)", proteins.len()))
        .id_salt("labelled_proteins_list")
        .default_open(false)
        .show(ui, |ui| {
            let filter_id = ui.id().with("labelled_filter");
            let mut filter: String = ui.data_mut(|d| d.get_temp::<String>(filter_id).unwrap_or_default());
            ui.horizontal(|ui| {
                ui.label("Search");
                ui.add(TextEdit::singleline(&mut filter).desired_width(240.0).hint_text("accession, gene or protein name"));
            });
            ui.data_mut(|d| d.insert_temp(filter_id, filter.clone()));
            let needle = filter.to_ascii_lowercase();
            let shown: Vec<&(String, String)> = proteins
                .iter()
                .filter(|(a, n)| {
                    needle.is_empty() || a.to_ascii_lowercase().contains(&needle) || n.to_ascii_lowercase().contains(&needle)
                })
                .collect();
            if shown.is_empty() {
                note(ui, "No protein matches the search.");
                return;
            }
            egui::ScrollArea::vertical()
                .id_salt("labelled_proteins")
                .max_height(220.0)
                .auto_shrink([false, true])
                .show_rows(ui, row_height, shown.len(), |ui, rows| {
                    for (accession, name) in &shown[rows] {
                        protein_row(ui, s, "labelled", accession, name);
                    }
                });
        });
}

const TARGET_TIP: &str = "Where the modification can occur, one target per row (phospho on S, T and Y is three rows):\n\
    • one amino acid: C, M, S, K, …\n\
    • ^ any peptide N-terminus (TMT, +229.162932); ^Q only when the peptide starts with Q (pyro-Glu, -17.026549), \
    ^E when it starts with E (pyro-Glu, -18.010565)\n\
    • $ any peptide C-terminus; $K only when the peptide ends with K\n\
    • [ the protein N-terminus (acetyl, +42.010565); [M only when the protein starts with M\n\
    • ] the protein C-terminus (amidation, -0.984016)\n\
    A terminus takes at most one amino acid after it. The Site rule column narrows a residue further (a position on \
    the peptide, a motif in the protein).";

/// The Modifications table's other columns (their headings and cells)
const TYPE_TIP: &str = "Fixed or variable:\n\
    • Fixed: on every occurrence of the target, always: carbamidomethyl C (+57.021464) after iodoacetamide, TMT on K \
    and the peptide N-terminus ^ (+229.162932)\n\
    • Variable: searched with and without: oxidised M (+15.994915), phospho on S, T and Y (+79.966331), acetyl on \
    the protein N-terminus [ (+42.010565). Each variable modification makes the search larger (Limits, below).";
const MASS_TIP: &str = "The monoisotopic mass the modification adds, in Da; negative for a loss. Examples: carbamidomethyl \
    +57.021464, oxidation +15.994915, phospho +79.966331, acetyl +42.010565, deamidation +0.984016, methyl +14.015650, \
    GlyGly (the ubiquitin remnant) +114.042927, TMTpro +304.207146, pyro-Glu from Q -17.026549.";
const MAX_PER_PEPTIDE_TIP: &str = "Variable modifications only: how often this modification may occur on one peptide, \
    e.g. 1 for a rare or large modification, 3 for phospho. 0: no limit of its own, only Max variable mods (Limits, \
    below) for all variable modifications together.";
const NAME_TIP: &str = "The name written to the results (ProForma), usually the Unimod accession: UNIMOD:4 \
    (carbamidomethyl), UNIMOD:35 (oxidation), UNIMOD:21 (phospho), UNIMOD:1 (acetyl), UNIMOD:7 (deamidation), \
    UNIMOD:121 (GlyGly). The presets and the Unimod lookup fill it in. Empty: the results give the mass instead, \
    e.g. M[+15.9949].";

/// Enter a Unimod accession, look the record up and add it at one of its sites
fn unimod_panel(ui: &mut Ui, s: &mut Settings, lk: &mut unimod::Lookup) {
    let tip = format!(
        "Type a Unimod accession number (the Accession # column of unimod.org's modification list), \
        e.g. 35 for oxidation or UNIMOD:21 for phospho, and press Enter. The name, monoisotopic mass and \
        allowed sites come from the copy of Unimod bundled with XNova (Unimod of {}): no internet \
        connection is needed.",
        unimod::BUNDLED_DATE
    );
    let tip = tip.as_str();
    let busy = lk.busy();
    ui.horizontal(|ui| {
        ui.label("Unimod accession #").on_hover_text(tip);
        let edit = ui
            .add(TextEdit::singleline(&mut lk.input).hint_text("e.g. 35").desired_width(100.0))
            .on_hover_text(tip);
        let enter = edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
        let look = ui.add_enabled(!busy, egui::Button::new("Look up")).on_hover_text(tip);
        if !busy && (look.clicked() || enter) {
            lk.start(ui.ctx());
        }
        if busy {
            ui.spinner();
            if lk.downloading {
                ui.label(RichText::new("Downloading Unimod from unimod.org…").weak());
            }
        }
    });
    ui.label(
        RichText::new(format!(
            "Modifications from Unimod (unimod.org; Creasy & Cottrell, Proteomics 2004), copy of {}. \
             © 2002-2006 Unimod, Design Science License, without any warranty.",
            unimod::BUNDLED_DATE
        ))
        .weak()
        .small(),
    )
    .on_hover_text(format!(
        "{}.\n\nXNova carries Unimod's XML export unchanged, with its license (the unimod folder of the \
         XNova download, and crates/sage-gui/assets/unimod in its repository).",
        unimod::NOTICE
    ));

    let entry = match &lk.result {
        None => return,
        Some(unimod::Found::Error(e)) => {
            ui.label(RichText::new(format!("✖ {e}")).color(theme::status_of(ui).bad));
            return;
        }
        Some(unimod::Found::Missing { accession, message, may_download }) => {
            let (accession, may_download) = (*accession, *may_download);
            ui.label(RichText::new(format!("✖ {message}")).color(theme::status_of(ui).bad));
            if may_download {
                let check = ui
                    .add_enabled(!busy, egui::Button::new("Check unimod.org"))
                    .on_hover_text(
                        "Download Unimod's current list (about 2.5 MB) from unimod.org, once. It is kept on this \
                         computer and used from then on; unimod.org is asked at most once a day.",
                    );
                if check.clicked() {
                    lk.check_online(ui.ctx(), accession);
                }
            }
            return;
        }
        Some(unimod::Found::Entry(entry)) => entry.clone(),
    };
    ui.group(|ui| {
        ui.horizontal(|ui| {
            ui.label(theme::bold(format!("{}  {}", entry.proforma(), entry.title)));
            ui.label(format!("({})", entry.full_name));
            ui.hyperlink_to(
                "view on unimod.org",
                format!("https://www.unimod.org/modifications_view.php?editid1={}", entry.accession),
            );
        });
        ui.label(format!("Monoisotopic mass {:+.6} Da   ·   composition {}", entry.mono_mass, entry.composition));
        ui.add_space(4.0);
        egui::Grid::new("unimod_sites").num_columns(5).spacing([14.0, 4.0]).striped(true).show(ui, |ui| {
            ui.label(theme::bold("Site"));
            ui.label(theme::bold("Position"));
            ui.label(theme::bold("Classification"));
            ui.label(theme::bold("Sage target")).on_hover_text(TARGET_TIP);
            ui.label("");
            ui.end_row();
            for spec in &entry.specificities {
                ui.label(&spec.site);
                ui.label(&spec.position);
                ui.label(&spec.classification);
                let Some(target) = &spec.target else {
                    ui.label(RichText::new("not supported").weak())
                        .on_hover_text("Sage can't express this site (e.g. a residue that is not a standard amino acid).");
                    ui.label("");
                    ui.end_row();
                    continue;
                };
                ui.monospace(target);
                ui.horizontal(|ui| {
                    for (kind, label) in [(ModKind::Fixed, "Add fixed"), (ModKind::Variable, "Add variable")] {
                        let added = s.mods.iter().any(|m| {
                            m.kind == kind && m.target == *target && (m.mass - entry.mono_mass).abs() < 1e-6
                        });
                        let b = ui
                            .add_enabled(!added, egui::Button::new(if added { "✔ added" } else { label }).small())
                            .on_hover_text(format!(
                                "Add {} ({:+.6} Da) on {target} as a {} modification.",
                                entry.title,
                                entry.mono_mass,
                                if kind == ModKind::Fixed { "fixed" } else { "variable" }
                            ));
                        if b.clicked() {
                            s.mods.push(Modification {
                                target: target.clone(),
                                mass: entry.mono_mass,
                                name: entry.proforma(),
                                kind,
                                max_count: 0,
                                ..Default::default()
                            });
                        }
                    }
                });
                ui.end_row();
            }
        });
    });
}

pub const SITE_RULE_TIP: &str = "Where the modification may sit, beyond its target (a single residue as the target):\n\
• Position: anywhere (default); not N-term: never the peptide's first residue; not C-term: never its last (GlyGly or \
acetyl on K, which stop trypsin cutting there); internal: neither.\n\
• Motif (optional): a PROSITE-style pattern around the modified residue, matched against the protein, so it can reach \
past the peptide's ends, up to 8 residues on each side.\n\
  - elements joined by -: a residue (N), x (any residue), [ST] (one of), {P} (none of)\n\
  - a count after an element repeats it: x(3) is x-x-x (1 to 16; one exact number, no ranges)\n\
  - the modified residue is the first element, or the one marked * (R-x-x-[ST]*)\n\
  - the target must be one of the residues the site allows; letters may be lower case\n\
Examples:\n\
  N-{P}-[ST]: the N-glycosylation sequon (deamidation +0.984016 on N, after PNGase F)\n\
  [ST]-P: proline-directed phosphorylation (an S row and a T row)\n\
  R-x-x-[ST]*, or R-x(2)-[ST]*: basophilic sites (PKA, Akt)\n\
  [ST]-x(2)-[DE]: acidic sites (CK2)\n\
  [VILMF]-K*-x-[ED]: the SUMO consensus, on K\n\
  R-G-G: arginine methylation in RGG motifs\n\
Positions past the protein's end never match. Decoys keep their targets' sites.";
pub const SEARCH_TIP: &str = "How a variable modification is searched:\n• indexed (default): every modified form is a peptide of the search index\n• library sites: indexed, but only at the protein sites the site library (below the table) lists for it, e.g. phospho only at the sites an earlier search localized (its sites.tsv): a much smaller search\n• mass offset: not indexed. Every spectrum is also searched at its precursor mass less the modification, with fragments matched shifted and not, and the modification is placed on each residue it may take. At most one per peptide, on a residue without another modification. For large or rare modifications that would grow the index too much, e.g. a crosslinker's monolinks (DSSO hydrolysed, 176.01433 on K). Linear searches only.\nFixed modifications are always indexed.";
pub const NEUTRAL_LOSS_TIP: &str = "Neutral losses (Da) of fragments that contain the modified residue: those fragments are also matched less the loss. Examples: 97.976896 (H3PO4) for phospho on S and T (the phospho presets fill it in); 63.998285 (CH3SOH) for oxidised M. Several: separated by commas, e.g. 97.976896, 79.966331. Leave empty for none.";

/// Position and motif of a modification (Modifications table, saved modifications)
pub fn site_rule_ui(
    ui: &mut Ui,
    id: impl std::hash::Hash,
    position: &mut settings::SitePosition,
    motif: &mut String,
    bad: bool,
) -> egui::Response {
    ui.horizontal(|ui| {
        ComboBox::from_id_salt(id)
            .width(95.0)
            .selected_text(settings::position_label(*position))
            .show_ui(ui, |ui| {
                for (p, label) in settings::SITE_POSITIONS {
                    ui.selectable_value(position, p, label);
                }
            });
        text_box(
            ui,
            TextEdit::singleline(motif).hint_text("motif, e.g. N-{P}-[ST]").text_color_opt(bad.then_some(Color32::RED)),
            MOTIF_WIDTH,
        );
    })
    .response
}

/// The window size at which no tab overflows, given how far the widest and
/// the tallest tab overflow a `window`-sized one, within the screen
/// (`monitor`, in points), and where to put the window to centre it there.
/// The window never shrinks.
fn fitted_window(
    window: egui::Vec2,
    overflow: egui::Vec2,
    monitor: Option<egui::Vec2>,
) -> (egui::Vec2, Option<egui::Pos2>) {
    let grow = |o: f32| if o > 0.0 { o + 8.0 } else { 0.0 };
    let mut size = window + egui::vec2(grow(overflow.x), grow(overflow.y));
    let Some(monitor) = monitor else {
        return (size, None);
    };
    // leave room for the window's borders, the title bar and the taskbar
    size.x = size.x.min(monitor.x - 20.0).max(window.x);
    size.y = size.y.min(monitor.y - 90.0).max(window.y);
    let position = egui::pos2(((monitor.x - size.x) / 2.0).max(0.0), ((monitor.y - size.y) / 2.0 - 30.0).max(0.0));
    (size, Some(position))
}

/// Widths of the motif and neutral-loss boxes (their hints show in full)
const MOTIF_WIDTH: f32 = 150.0;
const LOSS_WIDTH: f32 = 150.0;

/// A one-line text box `width` wide. A text box takes at most the width left
/// in its grid cell, and a grid sizes its columns from the previous frame
/// (from the heading at first), so a box in a table never grew past a narrow
/// heading: the motif box showed "mot" of its hint.
fn text_box(ui: &mut Ui, edit: TextEdit, width: f32) -> egui::Response {
    ui.allocate_ui(egui::vec2(width, ui.spacing().interact_size.y), |ui| ui.add(edit.desired_width(width))).inner
}

/// How a variable modification is searched (indexed, library sites, mass offset)
pub fn search_ui(ui: &mut Ui, id: impl std::hash::Hash, search: &mut settings::ModSearch, enabled: bool) -> egui::Response {
    ui.add_enabled_ui(enabled, |ui| {
        ComboBox::from_id_salt(id)
            .width(105.0)
            .selected_text(if enabled { settings::search_label(*search) } else { "indexed" })
            .show_ui(ui, |ui| {
                for (x, label) in settings::MOD_SEARCHES {
                    ui.selectable_value(search, x, label);
                }
            })
            .response
    })
    .inner
}

/// Neutral losses of a modification, Da
pub fn neutral_loss_ui(ui: &mut Ui, losses: &mut String) -> egui::Response {
    let bad = settings::parse_losses(losses).is_err();
    text_box(ui, TextEdit::singleline(losses).hint_text("Da, e.g. 97.976896").text_color_opt(bad.then_some(Color32::RED)), LOSS_WIDTH)
        .on_hover_text(NEUTRAL_LOSS_TIP)
}

/// "Add crosslinker monolink...": a row per crosslinker, a button per
/// quencher (water, ammonia, Tris); the crosslinker chosen on the
/// Crosslinking tab first
fn monolink_menu(ui: &mut Ui, s: &mut Settings) {
    let chosen = s.crosslink.enabled.then(|| s.crosslink.reagent.monolink_group()).flatten();
    let mut groups: Vec<&str> = Vec::new();
    for m in settings::MONOLINKS {
        let group = settings::monolink_group_of(m);
        if !groups.contains(&group) {
            groups.push(group);
        }
    }
    if let Some(c) = chosen {
        groups.sort_by_key(|g| *g != c);
    }
    ComboBox::from_id_salt("add_monolink")
        .selected_text("Add crosslinker monolink\u{2026}")
        .width(220.0)
        .height(400.0)
        .show_ui(ui, |ui| {
            ui.label(RichText::new("On K: change the target for S, T, Y or the protein N-terminus.").weak());
            egui::Grid::new("monolinks").num_columns(4).spacing([10.0, 4.0]).show(ui, |ui| {
                for group in groups {
                    if Some(group) == chosen {
                        ui.label(theme::bold(group)).on_hover_text("The crosslinker chosen on the Crosslinking tab");
                    } else {
                        ui.label(group);
                    }
                    for m in settings::MONOLINKS.iter().filter(|m| settings::monolink_group_of(m) == group) {
                        let name = if m.name.is_empty() { "reported by its mass" } else { m.name };
                        if ui
                            .button(settings::monolink_quencher(m))
                            .on_hover_text(format!("{}: {:+.6} Da on K, variable ({name})", m.label, m.mass))
                            .clicked()
                        {
                            s.mods.push(m.into());
                        }
                    }
                    ui.end_row();
                }
            });
        })
        .response
        .on_hover_text(
            "Add a crosslinker's monolink: one end of the linker on the protein, the other quenched by water \
             (hydrolyzed), ammonia (amidated) or Tris. A residue carrying a monolink is not counted as a link \
             site. In a linear search, 'mass offset' (Search column) keeps these large modifications out of the \
             index.",
        );
}

fn modifications_tab(
    ui: &mut Ui,
    s: &mut Settings,
    lk: &mut unimod::Lookup,
    lib: &mut library::Library,
    ed: &mut library::Editor,
) {
    heading(ui, "Modifications");
    note(ui, "Fixed modifications are always present (e.g. carbamidomethyl C after iodoacetamide). \
        Variable modifications may or may not be present; each one increases search time. Add rows from the menus \
        below or by their Unimod accession; hover over a column's heading for what it takes, with examples.");

    ui.horizontal(|ui| {
        ComboBox::from_id_salt("add_preset")
            .selected_text("Add common modification…")
            .width(280.0)
            // the common modifications and every crosslinker's monolinks
            .height(640.0)
            .show_ui(ui, |ui| {
                let mut offer = |ui: &mut Ui, p: &settings::Preset| {
                    let kind = if p.kind == ModKind::Fixed { "fixed" } else { "variable" };
                    let name = if p.name.is_empty() { "reported by its mass" } else { p.name };
                    if ui
                        .selectable_label(false, p.label)
                        .on_hover_text(format!("{:+.6} Da on {}, {} by default ({})", p.mass, p.target, kind, name))
                        .clicked()
                    {
                        s.mods.push(p.into());
                    }
                };
                for p in settings::PRESETS {
                    offer(ui, p);
                }
            })
            .response
            .on_hover_text("Pick a frequently used modification; mass and Unimod name are filled in.");
        monolink_menu(ui, s);
        if ui
            .button("Add custom modification")
            .on_hover_text("Add an empty row and enter the target and mass yourself.")
            .clicked()
        {
            s.mods.push(Modification {
                target: "K".into(),
                mass: 0.0,
                name: String::new(),
                kind: ModKind::Variable,
                max_count: 0,
                ..Default::default()
            });
        }
        library::mod_menu(ui, &mut s.mods, lib);
    });
    ui.add_space(4.0);
    unimod_panel(ui, s, lk);
    ui.add_space(6.0);

    let mut remove = None;
    egui::Grid::new("mods").num_columns(9).spacing([12.0, 6.0]).striped(true).show(ui, |ui| {
        ui.label(theme::bold("Type")).on_hover_text(TYPE_TIP);
        ui.label(theme::bold("Target")).on_hover_text(TARGET_TIP);
        ui.label(theme::bold("Mass shift")).on_hover_text(MASS_TIP);
        ui.label(theme::bold("Max per peptide")).on_hover_text(MAX_PER_PEPTIDE_TIP);
        ui.label(theme::bold("Name (optional)")).on_hover_text(NAME_TIP);
        ui.label(theme::bold("Site rule")).on_hover_text(SITE_RULE_TIP);
        ui.label(theme::bold("Neutral loss")).on_hover_text(NEUTRAL_LOSS_TIP);
        ui.label(theme::bold("Search")).on_hover_text(SEARCH_TIP);
        ui.label("");
        ui.end_row();

        for (i, m) in s.mods.iter_mut().enumerate() {
            ComboBox::from_id_salt(("kind", i))
                .width(90.0)
                .selected_text(if m.kind == ModKind::Fixed { "Fixed" } else { "Variable" })
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut m.kind, ModKind::Fixed, "Fixed");
                    ui.selectable_value(&mut m.kind, ModKind::Variable, "Variable");
                })
                .response
                .on_hover_text(TYPE_TIP);
            let bad = settings::check_target(&m.target).is_err();
            let target = ui.add(TextEdit::singleline(&mut m.target).desired_width(50.0).text_color_opt(bad.then_some(Color32::RED)));
            target.on_hover_text(TARGET_TIP);
            mass(ui, &mut m.mass).on_hover_text(MASS_TIP);
            ui.add_enabled_ui(m.kind == ModKind::Variable, |ui| theme::number(ui, &mut m.max_count, 0..=10, 1.0, |d| d))
                .inner
                .on_hover_text(MAX_PER_PEPTIDE_TIP);
            ui.add(TextEdit::singleline(&mut m.name).hint_text("UNIMOD:…").desired_width(110.0))
                .on_hover_text(NAME_TIP);
            let bad_rule = settings::rule_problem(m);
            let bad_motif = bad_rule.is_some() && !m.motif.trim().is_empty();
            site_rule_ui(ui, ("rule", i), &mut m.position, &mut m.motif, bad_motif)
                .on_hover_text(bad_rule.as_deref().unwrap_or(SITE_RULE_TIP));
            neutral_loss_ui(ui, &mut m.losses);
            search_ui(ui, ("search", i), &mut m.search, m.kind == ModKind::Variable).on_hover_text(SEARCH_TIP);
            ui.horizontal(|ui| {
                library::mod_save_button(ui, i, m, ed);
                if ui.small_button("✖").on_hover_text("Remove this modification").clicked() {
                    remove = Some(i);
                }
            });
            ui.end_row();
        }
    });
    if let Some(i) = remove {
        s.mods.remove(i);
        library::mod_row_removed(ed, i);
    }
    library::mod_panel(ui, &mut s.mods, lib, ed);

    heading(ui, "Limits");
    grid(ui, "modlimits", |ui| {
        row(ui, "Max variable mods", "Maximum variable modifications on one peptide (all kinds together). \
            Default 2; 3 is common for phospho studies. Higher values grow the search space quickly.",
            |ui| num(ui, &mut s.max_variable_mods, 1..=10, 1.0));
        row(ui, "Max combinations", "Hard cap on modified forms generated per peptide (including the unmodified \
            one). Unset = no cap. Useful against combinatorial explosion, e.g. 64.",
            |ui| optional(ui, &mut s.max_combinations, 64, "no limit", 1..=100_000, 16.0));
    });

    heading(ui, "Site library");
    note(ui, "Known modification sites, for variable modifications searched at library sites (Search column): a \
        tab-separated table with protein, position (1-based), residue and modification columns, such as the sites.tsv \
        of an earlier search with site localization.");
    grid(ui, "site_library", |ui| {
        row(ui, "Site library", "The table of sites (optional). Its modification column names a modification by its \
            name (UNIMOD:21) or mass (+79.96633). Sites are found on a peptide in each protein it belongs to; decoys \
            keep their targets' sites.",
            |ui| path_field(ui, &mut s.site_library, "sites.tsv (optional)", || {
                rfd::FileDialog::new()
                    .add_filter("Tables", &["tsv", "txt", "gz"])
                    .add_filter("All files", &["*"])
                    .pick_file()
            }));
        row(ui, "Max site q-value", "With a site_q column (as sites.tsv has): use only the sites at or below this \
            q-value. Default 0.01. A table without that column is used whole.",
            |ui| theme::number(ui, &mut s.site_library_q, 0.0..=1.0, 0.01, |d| d.max_decimals(3)));
    });
}

fn spectra_tab(ui: &mut Ui, s: &mut Settings) {
    heading(ui, "Mass tolerances");
    note(ui, "Tolerances are applied to the experimental mass: [-10, 10] ppm accepts peptides within 10 ppm either way.");
    grid(ui, "tol", |ui| {
        row(ui, "Precursor tolerance", "Allowed difference between measured and calculated precursor mass.\n\
            • Orbitrap / timsTOF: -10 to 10 ppm (or -20 to 20)\n\
            • Open search for unknown modifications: -500 to 100 da (raise the bucket size too)",
            |ui| tolerance(ui, "ptol", &mut s.precursor_tol));
        row(ui, "Fragment tolerance", "Allowed difference for fragment ions.\n\
            • Orbitrap HCD (high resolution MS2): -10 to 10 ppm (or ±20 ppm)\n\
            • timsTOF: -20 to 20 ppm\n\
            • Ion trap (low resolution MS2): -0.5 to 0.5 da",
            |ui| tolerance(ui, "ftol", &mut s.fragment_tol));
        row(ui, "Isotope errors", "Also accept precursors picked on the wrong isotope peak (C13 errors).\n\
            Example: -1 to 3 tries M-1 … M+3. Default 0 to 0 (off). Increases search time.",
            |ui| {
                let r = theme::number(ui, &mut s.isotope_errors.0, -5..=5, 1.0, |d| d.prefix("from "));
                r | theme::number(ui, &mut s.isotope_errors.1, -5..=5, 1.0, |d| d.prefix("to "))
            });
    });

    heading(ui, "Fragment charge");
    note(ui, "The precursor charge range is on the Database & enzyme tab.");
    grid(ui, "fragment_charge", |ui| {
        row(ui, "Max fragment charge", "Highest fragment ion charge to consider. Unset = precursor charge - 1. \
            Example: 1 for low charge peptides, 2 for most HCD data.",
            |ui| optional(ui, &mut s.max_fragment_charge, 2, "precursor charge - 1", 1..=6, 1.0));
    });

    heading(ui, "Spectrum processing");
    grid(ui, "spectrum", |ui| {
        row(ui, "Deisotope", "Collapse isotope peaks and assign charges to fragment peaks. Recommended for \
            high-resolution MS2 (Orbitrap, timsTOF) and for crosslink searches.",
            |ui| ui.checkbox(&mut s.deisotope, "deisotope MS2 spectra"));
        row(ui, "Chimeric spectra", "Search for a second co-fragmented peptide in each spectrum. \
            Ignored in crosslink searches.", |ui| ui.checkbox(&mut s.chimera, "report chimeric (co-isolated) peptides"));
        row(ui, "Wide window (DIA)", "Data-independent acquisition mode: ignore the precursor mass and use the \
            isolation window. Not supported for crosslink searches.",
            |ui| ui.checkbox(&mut s.wide_window, "DIA / wide-window search"));
        row(ui, "Min peaks", "Skip spectra with fewer peaks than this. Default 15.",
            |ui| num(ui, &mut s.min_peaks, 0..=1000, 1.0));
        row(ui, "Max peaks", "Keep only the N most intense peaks per spectrum. Unset = Sage's choice: 150, \
            or 300 for MS-cleavable crosslinkers (their doublet peaks are often weak).",
            |ui| optional(ui, &mut s.max_peaks, 150, "automatic (150; 300 for DSSO/DSBU)", 10..=5000, 10.0));
        row(ui, "Min matched peaks", "A PSM needs at least this many matched b/y (etc.) ions. Default 4.",
            |ui| num(ui, &mut s.min_matched_peaks, 1..=50, 1.0));
        row(ui, "timsTOF ion mobility", "How scan numbers of Bruker timsTOF data become 1/K0 (precursor mobility, \
            MS1 traces for LFQ and SILAC):\n\
            • calibrated (default): each frame's calibration in analysis.tdf (TimsCalibration), as Bruker's software \
            reports it\n\
            • linear: a straight line between the acquisition limits, as XNova 1.2 and earlier and upstream Sage \
            report it (off by up to about 0.02 1/K0)",
            |ui| {
                let r = ui.radio_value(&mut s.linear_mobility, false, "calibrated (instrument model)");
                r | ui.radio_value(&mut s.linear_mobility, true, "linear")
            });
        row(ui, "timsTOF ion mobility peaks", "Measure each DDA-PASEF precursor's peak along 1/K0: a Gaussian \
            fitted to its ions in its parent MS1 frame. The results then give its start and end (the centre \
            -/+ 2 sigma, 95% of its ions) and FWHM next to its 1/K0 and CCS. Peaks with fewer than 20 ion hits \
            are left empty. It decodes each run's MS1 frames: a few seconds per run.",
            |ui| ui.checkbox(&mut s.mobility_peaks, "measure start, end and FWHM"));
    });
}

fn scoring_tab(ui: &mut Ui, s: &mut Settings) {
    heading(ui, "Scoring & FDR");
    grid(ui, "scoring", |ui| {
        row(ui, "Score function", "Sage hyperscore (default) or the OpenMS hyperscore variant.", |ui| {
            let r = ui.radio_value(&mut s.openms_score, false, "Sage hyperscore");
            r | ui.radio_value(&mut s.openms_score, true, "OpenMS hyperscore")
        });
        row(ui, "PSMs per spectrum", "Number of peptide matches reported per spectrum. Default 1; use \
            e.g. 5 when rescoring with Percolator or mokapot. In crosslink searches only each spectrum's best \
            match takes part in the FDR; the others get q-values of 1.", |ui| num(ui, &mut s.report_psms, 1..=100, 1.0));
        row(ui, "Predict retention time", "Fit a retention time model and use the RT error as a feature for \
            rescoring (recommended). Required for LFQ: sage.exe switches it on when LFQ is on. How the runs' \
            retention times are aligned is set on the Quantification tab.",
            |ui| ui.checkbox(&mut s.predict_rt, "predict RT"));
        row(ui, "Protein grouping", "Group proteins that share the same peptide evidence (parsimony).",
            |ui| ui.checkbox(&mut s.protein_grouping, "group proteins"));
        row(ui, "Grouping peptide FDR", "Peptide q-value cutoff used when building protein groups. Default 0.01 (1%).",
            |ui| theme::number(ui, &mut s.protein_grouping_peptide_fdr, 0.0..=1.0, 0.01, |d| d.max_decimals(3)));
    });

    heading(ui, "Extra output");
    grid(ui, "extra", |ui| {
        row(ui, "Percolator input", "Also write results.sage.pin for rescoring with Percolator or mokapot.",
            |ui| ui.checkbox(&mut s.write_pin, "write .pin file"));
        row(ui, "HTML report", "Write an HTML summary report with plots.", |ui| ui.checkbox(&mut s.write_report, "write report"));
        row(ui, "Annotate matches", "Write matched_fragments.sage.tsv listing every matched fragment ion \
            (useful for plotting annotated spectra; large file).",
            |ui| ui.checkbox(&mut s.annotate_matches, "write matched fragment ions"));
        row(ui, "Annotator app files", "Only for the separate Annotator app (github.com/snijderlab/annotator); \
            XNova's \"Annotated spectra\" tab needs nothing extra.\n\
            Writes results.annotator.csv (linear matches) and crosslinks.annotator.csv: target \
            matches at 1% FDR as ProForma (a crosslink is PEPK[XLMOD:02126#XL1]R//AK[#XL1]R) with \
            each spectrum's position in its file. Open them in Annotator together with the \
            spectrum files.",
            |ui| ui.checkbox(&mut s.write_annotator, "write .annotator.csv files"));
    });

    heading(ui, "Spectral libraries");
    note(ui, "For DIA searches of the same samples in DIA-NN, Spectronaut or PEAKS: the confident PSMs \
        (1% PSM, peptide and protein FDR) become a spectral library, as EasyPQP makes one: for each precursor \
        the best PSM of every run, retention times on one scale across the aligned runs (0-100, or iRT) and, \
        from timsTOF runs, ion mobility (1/K0) calibrated across runs, then the median of the runs and each \
        fragment's median intensity. Written in two layouts: library.tsv (OpenSWATH columns: DIA-NN, PEAKS \
        Library Viewer, OpenSWATH) and library.spectronaut.xls (Spectronaut, also DIA-NN and PEAKS). A \
        crosslink search also writes xlibrary.tsv and xlibrary.spectronaut.xls: each crosslink at 1% FDR \
        (pairs and loop-links) as one precursor, its two peptides joined by _ and the crosslinker on the \
        linked residues, as Rappsilber Laboratory's xiDIA-library writes them for Spectronaut; xlibrary.tsv \
        has a decoy for each, which DIA-NN then uses instead of making its own.");
    grid(ui, "library", |ui| {
        row(ui, "Spectral libraries", "Write library.tsv and library.spectronaut.xls (and, with crosslinks, \
            xlibrary.tsv and xlibrary.spectronaut.xls) next to the results. The search keeps the matched \
            fragments of every PSM for them.",
            |ui| ui.checkbox(&mut s.spectral_library, "write spectral libraries"));
        row(ui, "Retention time", "iRT: calibrate the library's retention times to Biognosys' iRT kit peptides \
            found by the search (4 of the 11 needed; spike the kit into the runs). Otherwise, and when too few \
            are found, the aligned runs' times on a 0-100 scale, which DIA-NN, Spectronaut and PEAKS recalibrate \
            to their runs.",
            |ui| ui.add_enabled(s.spectral_library, egui::Checkbox::new(&mut s.library_irt, "iRT from the iRT kit peptides")));
        row(ui, "Shared peptides", "By default only peptides of a single protein (proteotypic) go into the \
            library, as EasyPQP does. Tick to also include peptides shared by several proteins (marked as not \
            proteotypic).",
            |ui| ui.add_enabled(s.spectral_library, egui::Checkbox::new(&mut s.library_shared, "include shared peptides")));
    });

    heading(ui, "Quality control");
    note(ui, "Every search writes digestion.tsv: the missed-cleavage, semi- and non-enzymatic rates of the \
        peptides at 1% FDR (decoy-corrected), and checks MS1 spectra for polymer contamination (PEG, PPG and \
        polysiloxane ladders; a warning above 5% of the MS1 signal). Both are summarised on the Progress tab \
        and in results.json.");
    grid(ui, "qc", |ui| {
        let custom = s.diagnostic_ions_list.is_some();
        row(ui, "Diagnostic ions", "Search every MS2 spectrum, before peak processing, for low-mass ions that mark a \
            modification: glycan oxonium ions (HexNAc 204.0867, its fragment 138.055, Hex 163.0601, NeuAc 292.1027), \
            the acetyl-lysine immonium ion (126.0913) and the phosphotyrosine immonium ion (216.0426), at 20 ppm. \
            Writes diagnostic_ions.tsv (file, scan, ion, m/z, relative intensity) and each ion's share of MS2 \
            spectra per file. A configuration file may list its own ions instead.",
            |ui| ui.checkbox(&mut s.diagnostic_ions, if custom { "search MS2 spectra for the configuration's diagnostic ions" } else { "search MS2 spectra for diagnostic ions" }));
        row(ui, "Entrapment proteins", "Estimate how many false discoveries the reported FDR lets through. Add \
            proteins that cannot be in the sample (another species' proteome, or shuffled sequences) to the FASTA \
            with this tag in their accession (e.g. >ENTRAP_sp|P12345|...). Every discovery that maps only to them is \
            false: entrapment.tsv gives, at 1% and 5% FDR, for PSMs, peptides, proteins and crosslink-spectrum \
            matches, a lower bound and the combined estimate of Wen et al. 2025 (the database ratio is taken from \
            the search). Leave empty for a normal search.",
            |ui| ui.add(TextEdit::singleline(&mut s.entrapment_tag).hint_text("tag, e.g. ENTRAP_").desired_width(140.0)));
        row(ui, "Site localization", "Localize variable modifications (phospho, acetyl, ...) on the best PSM of every \
            spectrum: each modification is moved over the residues that could carry it, and over decoy residues \
            that cannot, and every arrangement is rescored. results.sage.tsv gets localized_peptide (ProForma 2.0 \
            with localization scores where a site is uncertain, e.g. S[UNIMOD:21#g1(0.90)]T[#g1(0.10)]), \
            localization_probability and localization_q (false localization rate from arrangements won by a decoy \
            residue, for each modification on its own). sites.tsv lists the sites on proteins with a site-level q-value. Decoy residues: residues \
            none of the modifications can sit on (default A).",
            |ui| {
                let r = ui.checkbox(&mut s.localization, "localize modifications");
                ui.add_enabled(
                    s.localization,
                    TextEdit::singleline(&mut s.localization_decoys).hint_text("decoy residues").desired_width(60.0),
                )
                .on_hover_text("Residues used as decoy sites, e.g. A (default) or AL.");
                r
            });
    });
}

/// The Quantification tab: label-free, SILAC / dimethyl and TMT
/// quantification, and how MS1 peaks are traced for them
/// The Quantification tab; true when the Design tab should open
fn quant_tab(ui: &mut Ui, s: &mut Settings) -> bool {
    let mut open_design = false;
    heading(ui, "MS1 quantification");
    if s.crosslink.enabled {
        note(ui, "Crosslink search: label-free intensities are written per crosslinked peptide pair to \
            crosslinks.lfq.tsv (with each run's own peaks also per linked residue pair and protein pair: \
            crosslinks_lfq_residue_pairs.tsv, crosslinks_lfq_protein_pairs.tsv); TMT reporter intensities are \
            added as columns of crosslinks.sage.tsv; SILAC ratios per crosslinked species go to crosslinks.silac.tsv \
            (and per residue pair and protein pair: crosslinks_silac_residue_pairs.tsv, crosslinks_silac_protein_pairs.tsv).");
    }
    grid(ui, "quant", |ui| {
        row(ui, "Mode", "Which MS1 quantification:\n\
            • off\n\
            • label-free (LFQ): MS1 peak areas across all runs. Linear search: per peptide, in lfq.tsv. \
            Crosslink search: per crosslinked peptide pair (link-site isomers can't be told apart in MS1), in \
            crosslinks.lfq.tsv; runs are aligned on crosslinks identified in several runs. LFQ needs Predict retention \
            time (Scoring & output tab): sage.exe switches it on.\n\
            • labeling: SILAC, dimethyl or other MS1 labels (Labeling, below): every peptide is searched light and in \
            each labelled channel, and each channel's intensity and ratio to light are written per peptide, protein \
            and crosslink.\n\
            Both need MS1 spectra in the files. Isobaric labels (TMT) are set below, apart.",
            |ui| {
                let mut mode = if s.labels.enabled { 2 } else if s.lfq { 1 } else { 0 };
                let a = ui.radio_value(&mut mode, 0, "off");
                let b = ui.radio_value(&mut mode, 1, "label-free (LFQ)");
                let c = ui.radio_value(&mut mode, 2, "labeling (SILAC, dimethyl)");
                if a.clicked() || b.clicked() || c.clicked() {
                    s.lfq = mode == 1;
                    s.labels.enabled = mode == 2;
                }
                a | b | c
            });
        if s.lfq {
            row(ui, "Peak detection", "How each run's MS1 peaks are found.\n\
                • each run's own peaks (default; IonQuant's approach, Yu et al. 2020, 2021): every identified \
                ion's peak in the runs that identified it (min scans, min isotopes, apex or area), then \
                match-between-runs with a controlled FDR for the runs that did not, then normalization; \
                peptide and protein intensities (MaxLFQ) and FragPipe's tables. Settings below.\n\
                • XNova 2.5 tracing: every identified precursor traced in every run over one shared peak, as \
                XNova 2.5 and upstream Sage (no per-run FDR: an absent peptide still gets the noise in its \
                window). Kept for comparison; MS1 peak tracing settings below.",
                |ui| {
                    use sage_core::ms1quant::PeakDetection;
                    let r = ui.radio_value(&mut s.ms1.detection, PeakDetection::Features, "each run's own peaks");
                    r | ui.radio_value(&mut s.ms1.detection, PeakDetection::Xnova25, "XNova 2.5 tracing")
                });
            row(ui, "Presets", "LFQ-MBR: FragPipe 24's LFQ-MBR workflow (IonQuant's defaults, m/z tolerance \
                10 ppm, MaxLFQ min ions 1). Defaults: XNova's label-free defaults. Neither changes the experiment \
                design.",
                |ui| {
                    let a = ui.button("LFQ-MBR (FragPipe)");
                    if a.clicked() {
                        s.ms1 = settings::Ms1Quant::lfq_mbr();
                        s.lfq_ppm = 10.0;
                    }
                    let b = ui.button("Defaults");
                    if b.clicked() {
                        s.ms1 = Default::default();
                        let d = Settings::default();
                        s.lfq_ppm = d.lfq_ppm;
                        s.lfq_q = d.lfq_q;
                        s.lfq_combine_charges = d.lfq_combine_charges;
                        s.lfq_long_form = d.lfq_long_form;
                        s.lfq_spectral_angle = d.lfq_spectral_angle;
                        s.lfq_peak_scoring = d.lfq_peak_scoring;
                        s.lfq_integration = d.lfq_integration;
                        s.lfq_mobility_pct = d.lfq_mobility_pct;
                    }
                    a | b
                });
            row(ui, "Long-form table", "lfq_long.tsv, next to lfq.tsv: one row per peptide and run, with the \
                run's intensity, whether that run identified the peptide by MS2 itself (ms2_confirmed; otherwise \
                the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM \
                in the run's own retention times, its isotope spectral angle, and a row-level extraction q-value \
                from a decoy traced the same way in the same run (a diagnostic of each run's extraction, not a \
                calibrated match-between-runs FDR). Default on; switch off for very large studies \
                (peptides × runs rows).",
                |ui| ui.checkbox(&mut s.lfq_long_form, "write lfq_long.tsv"));
        }
    });

    let features = s.lfq && s.ms1.detection == sage_core::ms1quant::PeakDetection::Features;
    if s.labels.enabled {
        labeling_section(ui, s);
    }
    if features {
        features_sections(ui, s);
    }
    if features || s.labels.enabled {
        heading(ui, "Experiment design");
        open_design |= design_ui::summary_row(ui, s);
    }

    heading(ui, "MS1 peak tracing");
    grid(ui, "quant_tracing", |ui| {
        row(ui, "Retention-time alignment", "How the runs' retention times are put on one scale. LFQ, SILAC and \
            crosslink quantification trace each peptide around its aligned time, and the aligned time is also a \
            rescoring feature (Predict retention time, Scoring & output tab).\n\
            • nonlinear (default): the median time of each peptide shared by several runs; landmarks that disagree \
            are rejected by a robust fit, then a smooth monotone warp follows local gradient changes. Runs with \
            fewer than 16 shared peptides keep the robust straight line.\n\
            • linear: one straight line per run, as XNova 1.2 and earlier and upstream Sage.",
            |ui| {
                let r = ui.radio_value(&mut s.linear_alignment, false, "nonlinear");
                r | ui.radio_value(&mut s.linear_alignment, true, "linear")
            });
        if s.lfq || s.labels.enabled {
            row(ui, "LFQ q-value cutoff", "Only peptides (or crosslinks, by crosslink q-value) at or below this \
                q-value are quantified, by LFQ and SILAC. Default 0.01 (1% FDR).",
                |ui| theme::number(ui, &mut s.lfq_q, 0.0..=1.0, 0.01, |d| d.max_decimals(3)));
            row(ui, "MS1 tolerance", "Mass tolerance for tracing precursor isotopes in MS1, in ppm. Default 5; \
                10 for older or lower-resolution instruments.",
                |ui| theme::number(ui, &mut s.lfq_ppm, 0.5..=50.0, 1.0, |d| d.suffix(" ppm")));
            let grid_tracing = s.labels.enabled || s.ms1.detection == sage_core::ms1quant::PeakDetection::Xnova25;
            if grid_tracing {
            row(ui, "Ion mobility tolerance", "Runs with ion mobility (timsTOF) only: how far along ion mobility \
                each precursor's MS1 signal is traced, in percent of its 1/K0, for SILAC and the XNova 2.5 \
                tracing. Default 1%; sage.exe warns below 0.05% and above 4%.",
                |ui| theme::number(ui, &mut s.lfq_mobility_pct, 0.05..=4.0, 0.05, |d| d.suffix(" %").max_decimals(2)));
            row(ui, "Min spectral angle", "Minimum agreement (0 to 1) between the observed and theoretical isotope \
                envelope for a peak to be integrated. Default 0.7.",
                |ui| theme::number(ui, &mut s.lfq_spectral_angle, 0.0..=1.0, 0.05, |d| d.max_decimals(2)));
            row(ui, "Peak scoring", "Which peak of a precursor's MS1 trace is integrated, for SILAC and the \
                XNova 2.5 tracing. The runs' traces are time-warped onto each other, and every point of \
                the window around the expected retention time is scored over all runs together. The best point \
                whose isotope envelope passes the min spectral angle is the apex; the peak extends to either side \
                while the score stays above half the apex's (at most a fifth of the window each way).\n\
                • hybrid (default): spectral angle cubed × closeness to the expected time × square root of the \
                relative intensity\n\
                • retention time: the point closest to the expected time\n\
                • spectral angle: the best agreement with the theoretical isotope envelope\n\
                • intensity: the most intense point",
                |ui| {
                    ComboBox::from_id_salt("lfq_peak_scoring")
                        .selected_text(s.lfq_peak_scoring.label())
                        .show_ui(ui, |ui| {
                            for p in PeakScoring::ALL {
                                ui.selectable_value(&mut s.lfq_peak_scoring, p, p.label());
                            }
                        })
                        .response
                });
            row(ui, "Integration", "How each run's intensity is taken from the chosen peak, for SILAC and the \
                XNova 2.5 tracing.\n\
                • sum over the peak (default): the run's trace summed between the peak's bounds, an area\n\
                • apex: the run's trace at the peak's apex",
                |ui| {
                    let r = ui.radio_value(&mut s.lfq_integration, Integration::Sum, Integration::Sum.label());
                    r | ui.radio_value(&mut s.lfq_integration, Integration::Apex, Integration::Apex.label())
                });
            }
            row(ui, "Charge states", "On: sum all charge states into one intensity per peptide / crosslink \
                (default). Off: report each charge state separately.",
                |ui| ui.checkbox(&mut s.lfq_combine_charges, "combine charge states"));
        }
    });

    open_design |= isobaric_ui::isobaric_sections(ui, s);
    open_design
}

/// The Quantification tab's label-free sections with each run's own peaks
/// (IonQuant's settings, as FragPipe's Quant (MS1) tab has them)
fn features_sections(ui: &mut Ui, s: &mut Settings) {
    let m = &mut s.ms1;
    heading(ui, "Match between runs");
    grid(ui, "quant_mbr", |ui| {
        row(ui, "Match between runs", "Quantify an ion in the runs that did not identify it, from the runs that did \
            (IonQuant's method, Yu et al. 2021): each run takes as donors the runs that agree with it best (apex \
            times, intensities and 1/K0 of the ions both detect); a donor's ion is looked for at its time shifted \
            by the median shift of the ions around it; every transfer has an m/z-shifted decoy; an LDA score, \
            trained on the run's own identifications, and a mixture model give each transfer a probability and \
            an FDR. Runs given fraction numbers (Design tab) take donors of the same or adjacent fractions only, \
            as MaxQuant does. Off: only the runs that identified an ion get its intensity.",
            |ui| ui.checkbox(&mut m.mbr, "match between runs (MBR)"));
        if m.mbr {
            row(ui, "MBR ion FDR", "Transfers are accepted up to this ion-level FDR. Default 0.01 (1%).",
                |ui| theme::number(ui, &mut m.ion_fdr, 0.001..=1.0, 0.005, |d| d.max_decimals(3)));
            row(ui, "MBR peptide FDR", "Transfers grouped by peptide sequence in each run, each group judged by its \
                best transfer. Default 1 (not filtered). Only stricter than the ion FDR when that is set looser.",
                |ui| theme::number(ui, &mut m.peptide_fdr, 0.001..=1.0, 0.005, |d| d.max_decimals(3)));
            row(ui, "MBR protein FDR", "Transfers grouped by protein in each run, each group judged by its best \
                transfer. Default 1 (not filtered). Only stricter than the ion FDR when that is set looser.",
                |ui| theme::number(ui, &mut m.protein_fdr, 0.001..=1.0, 0.005, |d| d.max_decimals(3)));
            row(ui, "MBR RT tolerance", "The ions both runs detect within this many minutes of a transfer align it \
                locally; its window is twice their spread. Default 1 min.",
                |ui| theme::number(ui, &mut m.mbr_rt_tolerance, 0.05..=10.0, 0.1, |d| d.suffix(" min").max_decimals(2)));
            row(ui, "MBR IM tolerance", "Runs with ion mobility (timsTOF): the ions within this 1/K0 of a transfer \
                place it in ion mobility. Default 0.05.",
                |ui| theme::number(ui, &mut m.mbr_mobility_tolerance, 0.001..=0.5, 0.005, |d| d.max_decimals(3)));
            row(ui, "MBR top runs", "Donor runs per run. Default 10.",
                |ui| num(ui, &mut m.top_runs, 1..=1000, 1.0));
            row(ui, "MBR min correlation", "Minimum agreement between a donor and the run (0 to 1). Default 0.",
                |ui| theme::number(ui, &mut m.min_correlation, 0.0..=1.0, 0.05, |d| d.max_decimals(2)));
        }
    });

    heading(ui, "Peak detection");
    grid(ui, "quant_features", |ui| {
        row(ui, "RT tolerance", "An identified ion's peak must have its apex within this many minutes of the \
            identification. Default 0.4 min.",
            |ui| theme::number(ui, &mut m.rt_tolerance, 0.05..=10.0, 0.1, |d| d.suffix(" min").max_decimals(2)));
        row(ui, "IM tolerance", "Runs with ion mobility (timsTOF): the ion is looked for within this 1/K0 of its \
            identification. With raw ion events, its own peak along 1/K0 is traced inside this window (as IonQuant \
            does) and only that peak is summed; with merged peaks, the whole window is summed. Default 0.05.",
            |ui| theme::number(ui, &mut m.mobility_tolerance, 0.001..=0.5, 0.005, |d| d.max_decimals(3)));
        row(ui, "timsTOF MS1", "Where timsTOF runs' MS1 signal is read from:\n\
            • raw ion events (default): every ion event of the run's MS1 frames, read again for quantification, \
            within each ion's own peak along 1/K0\n\
            • merged peaks: the merged MS1 peaks the search reads, at most 10,000 per frame (a 2018 timsTOF Pro \
            frame holds about 290,000 events); XNova 2.5's choice\n\
            On the HYE benchmark (PXD014777, 2018 timsTOF Pro) raw ion events gave 98% of the identifications a \
            peak (merged peaks 91%), three times as many matches between runs and 28% more proteins with a ratio, \
            with tighter ratios; merged peaks came a little closer to the expected yeast ratio (+0.87 against +0.79).",
            |ui| {
                use sage_core::ms1quant::TimsMs1;
                let a = ui.radio_value(&mut m.timstof_ms1, TimsMs1::Raw, "raw ion events");
                a | ui.radio_value(&mut m.timstof_ms1, TimsMs1::Merged, "merged peaks")
            });
        if m.timstof_ms1 == sage_core::ms1quant::TimsMs1::Raw {
            row(ui, "timsTOF m/z tolerance", "m/z tolerance of raw timsTOF ion events. Default 10 ppm, as IonQuant's: \
                on PXD014777 it gave ratios closer to the expected ones than 15 ppm (E. coli -1.98 against -1.88, \
                expected -2) with the same counts. Single events scatter more than merged peaks: on a 2025 timsTOF \
                SCP run 87% of an ion's events lie within 10 ppm and 98% within 15.",
                |ui| theme::number(ui, &mut m.timstof_ppm, 1.0..=100.0, 1.0, |d| d.suffix(" ppm").max_decimals(1)));
        }
        row(ui, "Min scans", "MS1 scans in the peak that must carry the monoisotopic peak. Default 3.",
            |ui| num(ui, &mut m.min_scans, 1..=100, 1.0));
        row(ui, "Min isotopes", "Isotope peaks (monoisotopic first, each following its trace) a peak needs. \
            Default 2.", |ui| num(ui, &mut m.min_isotopes, 1..=3, 1.0));
        row(ui, "Intensity", "How an ion's intensity is taken from its peak:\n\
            • auto (default): area when the runs sample their peaks well (a median of 6 or more MS1 scans above \
            half height), apex otherwise; chosen once for all runs, so that ratios compare like with like\n\
            • apex: the summed isotopes at the apex\n\
            • area: the summed isotopes integrated over the peak",
            |ui| {
                use sage_core::ms1quant::IntensityMode;
                let a = ui.radio_value(&mut m.intensity, IntensityMode::Auto, "auto");
                let b = ui.radio_value(&mut m.intensity, IntensityMode::Apex, "apex");
                a | b | ui.radio_value(&mut m.intensity, IntensityMode::Area, "area")
            });
        row(ui, "Formula", "Elemental formulas of modifications, for the isotope envelopes peaks are checked \
            against (IonQuant's Formula): separated by ;, with counts in parentheses, e.g. C(2)H(2)O;HO(3)P;2H(4)C(2). \
            Each modification takes the formula closest to its mass (within 0.01 Da). Modifications picked from \
            Unimod bring their own, and common ones (carbamidomethyl, oxidation, phospho, acetyl, TMT, SILAC \
            labels and more) are known; any other is taken as averagine of its mass. The search log says which.",
            |ui| {
                let r = ui.add(egui::TextEdit::singleline(&mut m.formula).hint_text("e.g. C(2)H(2)O;HO(3)P").desired_width(240.0));
                if let Err(e) = sage_core::formula::parse_list(&m.formula) {
                    ui.label(RichText::new(e).color(theme::status_of(ui).bad));
                }
                r
            });
    });

    heading(ui, "Normalization and proteins");
    grid(ui, "quant_proteins", |ui| {
        row(ui, "Normalize across runs", "IonQuant's normalization: the run with the most ions is the reference; \
            every other run is shifted by the median log-ratio of the ions it shares with it, in ten bins by \
            intensity (the ions' mean intensity in the two runs). Fractionated samples (several runs of one sample, \
            Design tab): a sample's fractions are not compared with each other; each run's factor is fitted so that \
            the ions' intensities summed over each sample's fractions change least from sample to sample (MaxLFQ's \
            delayed normalization, robust to the ions that really change). The peptide and protein tables are \
            normalized; lfq.tsv keeps the extracted intensities.",
            |ui| ui.checkbox(&mut m.normalize, "normalize intensities across runs"));
        row(ui, "MaxLFQ", "MaxLFQ intensities (Cox et al. 2014) for peptides and proteins: the ratios of every \
            pair of samples from the ions they share, combined by least squares.",
            |ui| ui.checkbox(&mut m.maxlfq, "MaxLFQ intensity"));
        if m.maxlfq {
            row(ui, "MaxLFQ min ions", "Ions two samples must share for their ratio. Default 2, as in IonQuant's \
                paper and MaxQuant: it keeps a protein seen through a single ion, often a false one, out of a \
                sample (on PXD014415, yeast proteins in human-only samples: 15 instead of 156). FragPipe's \
                workflows, and the LFQ-MBR preset, use 1.",
                |ui| num(ui, &mut m.min_ions, 1..=100, 1.0));
        }
        row(ui, "Peptide-protein uniqueness", "Which peptides count for a protein group's intensity:\n\
            • unique+razor (default): its unique peptides, and each shared peptide for the group with the most \
            peptides\n\
            • unique: its unique peptides only\n\
            • all: every peptide it has",
            |ui| {
                use sage_core::ms1quant::Uniqueness;
                let a = ui.radio_value(&mut m.uniqueness, Uniqueness::UniqueRazor, "unique+razor");
                let b = ui.radio_value(&mut m.uniqueness, Uniqueness::Unique, "unique");
                a | b | ui.radio_value(&mut m.uniqueness, Uniqueness::All, "all")
            });
        row(ui, "Top N ions", "A protein's intensity: the sum of its N ions found most often (0: all). Default 0.",
            |ui| num(ui, &mut m.top_n, 0..=1000, 1.0));
        row(ui, "Min freq", "Share of samples (0 to 1) an ion must be found in to count for its protein's \
            intensity. Default 0.", |ui| theme::number(ui, &mut m.min_freq, 0.0..=1.0, 0.05, |d| d.max_decimals(2)));
        row(ui, "Min experiments", "Experiments an ion must be found in to count for its protein's intensity. \
            Default 1.", |ui| num(ui, &mut m.min_experiments, 1..=1000, 1.0));
        row(ui, "iBAQ", "Experimental, as IonQuant's: each protein's intensity over its length.",
            |ui| ui.checkbox(&mut m.ibaq, "iBAQ intensity"));
        row(ui, "Excluded mods", "Modifications left out of peptide and protein intensities, as IonQuant writes \
            them: residues and mass, separated by ; (e.g. M15.9949;STY79.96633; n for the N-terminus).",
            |ui| ui.add(egui::TextEdit::singleline(&mut m.exclude_mods).hint_text("e.g. M15.9949").desired_width(240.0)));
    });

    heading(ui, "Tables");
    grid(ui, "quant_tables", |ui| {
        row(ui, "FragPipe tables", "Also write FragPipe's combined_ion.tsv, combined_modified_peptide.tsv, \
            combined_peptide.tsv, combined_protein.tsv and experiment_annotation.tsv, with FragPipe's columns, \
            so that FragPipe-Analyst reads XNova's results. lfq_proteins.tsv (XNova's protein table) is always \
            written.",
            |ui| ui.checkbox(&mut m.fragpipe_tables, "write FragPipe's tables"));
        row(ui, "MSstats", "Also write MSstats.csv: every ion in every run, for MSstats.",
            |ui| ui.checkbox(&mut m.msstats, "write MSstats.csv"));
        row(ui, "Site table", "Also write lfq_sites.tsv: each modification site's intensity per sample, as \
            IonQuant's site reports give them (the columns are XNova's own, keyed like sites.tsv). A peptide counts \
            for a site where its best PSM localizes the modification there. With Site localization (Scoring & output \
            tab) on, sites take their localization probabilities; with it off, only the sites a peptide leaves no \
            choice about count.",
            |ui| ui.checkbox(&mut m.site_reports, "write lfq_sites.tsv"));
        if m.site_reports {
            row(ui, "Min site probability", "Localization probability (0 to 1) a peptide's best PSM must give a \
                site for the peptide's intensity to count there. Default 0.75, as FragPipe's.",
                |ui| theme::number(ui, &mut m.min_site_probability, 0.0..=1.0, 0.05, |d| d.max_decimals(2)));
        }
    });

}

/// The Quantification tab's labeling section: IonQuant's labeling settings,
/// as FragPipe's Quant (MS1) tab has them (Light, Medium, Heavy, Re-quantify,
/// Peptide-protein uniqueness), and the tables
fn labeling_section(ui: &mut Ui, s: &mut Settings) {
    heading(ui, "Labeling");
    grid(ui, "quant_labels", |ui| {
        row(ui, "Label presets", "Sets Light, Medium and Heavy:\n\
            • SILAC duplex: Lys8 (13C6 15N2) and Arg10 (13C6 15N4) heavy\n\
            • SILAC triplex, FragPipe's SILAC3 workflow: Lys4 (2H4) and Arg6 (13C6) medium, Lys8 and Arg10 heavy\n\
            • dimethyl duplex and triplex (Boersema et al. 2009): light +28.0313 (CH2O), medium +32.0564 (CD2O), \
            heavy +36.0757 (13CD2O with NaBD3CN) on every K and peptide N-terminus. The light label is added as a fixed \
            modification (leave it out of the Modifications tab); an acetylated protein N-terminus stays unlabelled. \
            A dimethylated lysine does not crosslink.\n\
            custom: labels typed below.",
            |ui| {
                let current = s.labels.preset();
                ComboBox::from_id_salt("label_preset")
                    .selected_text(current.map_or("custom", |p| p.label()))
                    .width(330.0)
                    .show_ui(ui, |ui| {
                        for p in settings::LabelPreset::ALL {
                            if ui.selectable_label(current == Some(p), p.label()).clicked() {
                                s.labels.set(p);
                            }
                        }
                    })
                    .response
            });
        row(ui, "Light", "The light channel's labels, in IonQuant's notation (FragPipe's Light): the labelled \
            sites, then the label's mass, each such item separated by ;. Sites are residues (A-Z), n (the peptide \
            N-terminus), c (the C-terminus) and * (any residue; a residue named on its own takes its own mass). \
            SILAC: K0;R0 (light is unlabelled; 0 names a site without a label). Chemical labels: Kn28.0313 (dimethyl), \
            added as fixed modifications.",
            |ui| label_field(ui, &mut s.labels.light, "K0;R0"));
        row(ui, "Medium", "The medium channel's labels, in the same notation, as full masses: K4.025107;R6.020129 \
            (Lys4, Arg6) for SILAC triplex, Kn32.056407 for dimethyl. Empty: no medium channel.",
            |ui| label_field(ui, &mut s.labels.medium, "none, e.g. K4.025107;R6.020129"));
        row(ui, "Heavy", "The heavy channel's labels: K8.014199;R10.008269 (Lys8, Arg10) for SILAC, Kn36.07567 for \
            dimethyl. Empty: no heavy channel. Usual SILAC labels: Lys4 4.025107 (2H4), Lys6 and Arg6 6.020129 \
            (13C6), Lys8 8.014199 (13C6 15N2), Arg10 10.008269 (13C6 15N4); C-terminal 18O labelling c4.008491.\n\
            Every peptide is searched light and in each channel, with all of its labelled sites labelled (no mixed \
            states), so the search takes 2 or 3 times as long. A SILAC-labelled lysine still crosslinks. \
            results.sage.tsv and crosslinks.sage.tsv get a silac_channel column.",
            |ui| label_field(ui, &mut s.labels.heavy, "e.g. K8.014199;R10.008269"));
        row(ui, "Re-quantify", "On (default, as IonQuant's): every channel of an identified peptide (or \
            crosslinked species) is quantified, also those without an identification of their own, over the same MS1 \
            peak. Off: a channel is quantified only in the runs where it was identified itself, so a ratio needs both \
            channels identified.",
            |ui| ui.checkbox(&mut s.ms1.requantify, "quantify the channels without an identification of their own"));
        row(ui, "Min channel correlation", "A channel other than a run's most intense one is quantified there \
            only when its MS1 trace over the shared peak follows the most intense channel's: their Pearson \
            correlation is at least this (-1 to 1). Labels co-elute, so a trace that does not follow is another \
            ion, or noise. Default 0; -1 turns the check off. On a SILAC dilution series (PRIDE PXD022659, \
            re-quantify on) the check kept 95% of the peptides from 70 to 30% heavy and took their ratios from \
            within 0.57-0.67 to within 0.50-0.58 of the design (root mean square), and it measured the 1% heavy \
            mix at log2 -6.8 (designed -6.6), where re-quantified heavy channels of other ions otherwise gave -4.7. \
            Higher values keep fewer peptides with ratios a little closer (0.5: 86% of them, within 0.48 to 0.55).",
            |ui| theme::number(ui, &mut s.ms1.min_channel_correlation, -1.0..=1.0, 0.05, |d| d.max_decimals(2)));
        row(ui, "Min scans", "Labeling (FragPipe's label tables and XNova's own): a channel keeps its intensity \
            in a run only where its own peak has at least this many MS1 scans with its monoisotopic peak, and at \
            least Min isotopes isotopes, and its isotope envelope reaches the Min spectral angle (MS1 peak tracing, \
            below); otherwise it counts as missing (IonQuant's feature criteria). On a SILAC dilution series (PRIDE PXD022659) they cut the 1:1 \
            peptide ratios off by more than 2-fold from 12.5% to 7.3%. Default 3; the same setting as Min scans of \
            label-free quantification.",
            |ui| num(ui, &mut s.ms1.min_scans, 1..=100, 1.0));
        row(ui, "Min isotopes", "Labeling: the isotope peaks (of the first three) a channel's peak needs in a \
            run. Default 2; the same setting as Min isotopes of label-free quantification.",
            |ui| num(ui, &mut s.ms1.min_isotopes, 1..=3, 1.0));
        if s.crosslink.enabled {
            row(ui, "Mixed crosslinks", "Off (default): a crosslink joins peptides of one channel, since they come \
                from the same cells. On: also crosslinks between channels (light-heavy), e.g. when lysates were mixed \
                before crosslinking; they are identified (crosslinks.sage.tsv, silac_channel mixed) but not quantified.",
                |ui| ui.checkbox(&mut s.labels.mixed, "crosslinks between channels"));
        }
        row(ui, "Peptide-protein uniqueness", "Which peptides count for a protein's ratios \
            (protein_label_quant.tsv, silac_proteins.sage.tsv), as in label-free quantification:\n\
            • unique+razor (default): its unique peptides, and each shared peptide for the protein group with the \
            most peptides\n\
            • unique: its unique peptides only\n\
            • all: every peptide it has",
            |ui| {
                use sage_core::ms1quant::Uniqueness;
                let m = &mut s.ms1;
                let a = ui.radio_value(&mut m.uniqueness, Uniqueness::UniqueRazor, "unique+razor");
                let b = ui.radio_value(&mut m.uniqueness, Uniqueness::Unique, "unique");
                a | b | ui.radio_value(&mut m.uniqueness, Uniqueness::All, "all")
            });
        row(ui, "Normalize ratios", "The label tables' log2 ratios (ion, peptide and protein) centred on the median \
            of the ratios within 1.5-fold, as IonQuant normalizes them (its changelog, 1.5.5), which corrects unequal \
            mixing. Switch it off for samples mixed at known ratios other than 1:1. silac.sage.tsv and \
            silac_proteins.sage.tsv are never normalized. The same setting as Normalize across runs of label-free \
            quantification.",
            |ui| ui.checkbox(&mut s.ms1.normalize, "centre the label tables' ratios"));
        row(ui, "FragPipe tables", "Also write FragPipe's label tables, ion_label_quant.tsv, \
            peptide_label_quant.tsv and protein_label_quant.tsv, with FragPipe's columns: each channel's intensity, \
            the log2 ratios ML, HL and HM, the Pearson correlations of the channels' traces, traced MS1 scans, \
            isotopes, apex retention time, isotope-envelope divergence (log10 KL) and best PSM probability. One set \
            per sample of the experiment design (several samples: a folder each). silac.sage.tsv and \
            silac_proteins.sage.tsv are always written. The same setting as FragPipe tables of label-free \
            quantification.",
            |ui| ui.checkbox(&mut s.ms1.fragpipe_tables, "write FragPipe's label tables"));
    });
}

/// A label field in IonQuant's notation, and what is wrong with it
fn label_field(ui: &mut Ui, text: &mut String, hint: &str) -> egui::Response {
    ui.horizontal(|ui| {
        let r = ui.add(egui::TextEdit::singleline(text).hint_text(hint).desired_width(260.0));
        if let Err(e) = sage_core::silac::parse_labels(text) {
            ui.label(RichText::new(e).color(theme::status_of(ui).bad));
        }
        r
    })
    .inner
}

const XIVIEW_TIP: &str = "Show the crosslinks of this results folder in xiVIEW (network, matrix, circular \
    and 3D structure views, filters, FDR and annotated spectra), in your web browser. xiVIEW runs on this \
    computer: sage-gui serves it and the results on 127.0.0.1 while it is open. UniProt features and PDB \
    structures are downloaded when you use those views.\n\n\
    xiVIEW, xiNET and xiSPEC: Rappsilber Laboratory (rappsilberlab.org). Please cite xiVIEW (Combe et al., \
    J. Mol. Biol. 2024, doi:10.1016/j.jmb.2024.168656), xiSPEC (Kolbowski et al., Nucleic Acids Res. 2018) and \
    xiNET (Combe et al., Mol. Cell. Proteomics 2015) when you use them; see the README.";

const EXPLORER_TIP: &str = "Open this results folder's explorer (explorer.html) in your web browser: the experiment, \
    its LC and MS methods and design, QC over acquisition time, proteins, peptides and crosslinks, and statistics \
    (comparisons with volcano plots, PCA, correlation and heat maps) with figures you can edit and download. \
    Change conditions or leave samples out there and every statistic follows. One file: it works offline and can be \
    shared. Every search writes it; for a folder searched before, XNova writes it first.";

/// A local file as a `file:///` address for the web browser
/// Does an explorer page read its data from the `explorer` folder beside it
/// (a large experiment), rather than hold them? Said near its start.
fn explorer_reads_folder(page: &Path) -> bool {
    let mut head = [0u8; 4096];
    let n = std::fs::File::open(page).and_then(|mut f| std::io::Read::read(&mut f, &mut head)).unwrap_or(0);
    String::from_utf8_lossy(&head[..n]).contains(r#"<meta name="xnova-data" content="folder">"#)
}

fn file_url(path: &Path) -> String {
    let text = path.display().to_string().replace('\\', "/");
    let mut url = String::from("file:///");
    for c in text.trim_start_matches('/').chars() {
        match c {
            ' ' => url.push_str("%20"),
            '#' => url.push_str("%23"),
            '%' => url.push_str("%25"),
            '?' => url.push_str("%3F"),
            _ => url.push(c),
        }
    }
    url
}

/// Open a web page in the default web browser: the browser registered for
/// http (Windows: Settings > Apps > Default apps), started with the page;
/// if that fails, the system's URL handler
fn open_url(url: &str) -> Result<(), String> {
    let Err(e) = webbrowser::open(url) else { return Ok(()) };
    #[cfg(windows)]
    let fallback = std::process::Command::new("rundll32").args(["url.dll,FileProtocolHandler", url]).spawn();
    #[cfg(target_os = "macos")]
    let fallback = std::process::Command::new("open").arg(url).spawn();
    #[cfg(all(unix, not(target_os = "macos")))]
    let fallback = std::process::Command::new("xdg-open").arg(url).spawn();
    fallback.map(|_| ()).map_err(|f| format!("{e}; {f}"))
}

const VIEW_TIP: &str = "Show the matches of this results folder on the \"Annotated spectra\" tab: \
    each spectrum annotated with Annotator's engine (built in), linear and crosslinked.";

const RAWVIEW_TIP: &str = "Open XNova's raw-data viewer in your web browser: a timsTOF run's heat maps \
    (RT × m/z, RT × 1/K0, m/z × 1/K0), spectra, XICs and mobilograms, or a Thermo run's (RT × m/z), \
    with their DIA windows; a results folder's identifications on its raw data, each match's precursor, \
    isotopes and annotated MS2; and every result table with filters. Served by XNova on this computer \
    (keep XNova open while you use it).";

const RAWVIEW_RESULTS_TIP: &str = "Open this results folder in XNova's raw-data viewer (in your web browser): \
    its identifications on the raw data of its timsTOF and Thermo runs, the precursor, isotopes, mobilogram \
    (timsTOF) and annotated MS2 of each match, and every result table with filters.";

const NEW_VERSIONS_TIP: &str = "When sage-gui starts, at most once a day, it can ask GitHub \
    (api.github.com/repos/xLinkKnight/XNova/releases/latest) for XNova's latest release, and show a \
    newer one next to the version number at the right end of the toolbar. The request carries XNova's \
    version number and nothing about your searches or files; nothing is downloaded. \"Don't check\" \
    holds for this version: the next version you install asks again.";

const DISULFIDE_NOTE: &str = "Disulfides: block the free cysteines before digestion (N-ethylmaleimide or \
    iodoacetamide, without reduction) and search the block as a variable modification on C, never a fixed one \
    (Modifications tab); a fixed one leaves no cysteine to link. Digest at pH 6.5 or below, or with pepsin, so \
    that the bonds do not reshuffle; trypsin with Glu-C or Asp-N cuts disulfide-rich proteins better. Acquire \
    HCD (NCE about 27) on charges 3 to 7, and 2 for loop-links. Two copies of one peptide joined by two \
    bonds (an antibody hinge) need Multivalent crosslinks. Linked species are often large: on NISTmAb, \
    peptides of 2 to 80 residues up to 8,000 Da with 3 missed cleavages (Database & enzyme tab), isotope \
    errors -1 to 1 and fragment charges up to 4 (Tolerances & spectra tab) found the most.";

const FRAGMENT_ISOTOPES_TIP: &str = "Also match a fragment ion at the isotope peaks its isotope envelope makes about \
    as tall as its monoisotopic peak, or taller: one more from 0.9 kDa, two from 2.8 kDa, three from 4.6 kDa. A \
    linked fragment carries the whole other peptide and often weighs several kDa; in spectra with few peaks, \
    or centroided at modest resolution, its monoisotopic peak is often missing, and deisotoping cannot recover \
    it. Each ion still counts once. Ticked by default for disulfides only (see CROSSLINKING.md, Disulfide \
    bonds); not yet measured for other reagents.";

const DISULFIDE_IONS_TIP: &str = "HCD and CID seldom break a disulfide: most fragments keep the bond and carry \
    the other peptide, and that is how the search finds a pair. When the bond does break, it leaves its two \
    cysteines as a thiol (+0) and a thioaldehyde (-2.016 Da), when S-S breaks, or as a persulfide (+31.972 Da) \
    and a dehydroalanine (-33.988 Da), when C-S breaks (Dong et al. 2021, NISTmAb). On: the fragments of each \
    peptide that hold its cysteine in one of these forms (pb and py ions, as pLink-SS scores them) count with \
    its other matched ions in its score, for targets and decoys alike; none is required. A loop-link's ring, \
    once open, gives ions that hold one cysteine. The peptides released whole (P, P-2H, P+S, P-H2S) are \
    looked for as diagnostic ions either way. Off by default: these ions are weak, and on the NISTmAb runs of \
    PXD023358 matching them cost 6% (Lumos) and 24% (Q Exactive) of the crosslink matches at 1% FDR, though on \
    the Lumos runs they found one bond more (CH1, a 7.9 kDa species: 20 matches).";

const DISULFIDE_ETD_TIP: &str = "For ETD or EThcD spectra only. ETD breaks a disulfide before the backbone \
    and releases both peptides, one with a thiol, the other with a thiyl radical (1.008 Da lighter), \
    usually among the most intense peaks. On: each pair is found from a released peptide's peak, its \
    partner's mass following from the precursor, as SlinkS does (Liu, van Breukelen & Heck 2014); the \
    partner's own released peak is counted (stub_peaks) but not required, and a pair needs no linked ions. \
    Each pair is then scored on its fragments, with the cysteine carrying the partner or a form the broken \
    bond leaves: set the fragment ions to c and z for ETD, or b, y, c and z for EThcD (Database & enzyme \
    tab). Loop-links release nothing and are searched as before. HCD or CID data: leave it off; their bond \
    seldom breaks, and most disulfides would be missed. Not tested on real ETD data yet. Off by default.";

const DISULFIDE_ETD_WARNING: &str = "ETD / EThcD disulfide search on: for ETD or EThcD spectra only. Pairs \
    are found from the two peptides ETD releases when it breaks the S-S bond; HCD and CID spectra seldom \
    show them, and most disulfides would be missed. Fragment ions: c and z for ETD; b, y, c and z for \
    EThcD (Database & enzyme tab).";

fn crosslink_tab(ui: &mut Ui, s: &mut Settings, lib: &mut library::Library, ed: &mut library::Editor) {
    heading(ui, "Crosslinking (XL-MS)");
    ui.checkbox(&mut s.crosslink.enabled, theme::bold("Search for crosslinked peptides"))
        .on_hover_text("Turns this into a crosslink search: results go to crosslinks.sage.tsv \
            (and, with 'Linear search' below, on by default, the usual bottom-up results: \
            results.sage.tsv, peptides.sage.tsv and proteins.sage.tsv). \
            Label-free, SILAC and TMT quantification work (Quantification tab); chimera, DIA and parquet \
            output are not used in this mode. \
            Details: CROSSLINKING.md");
    note(ui, "Recommended settings: 2 missed cleavages, deisotoping on, precursor charge 3 to 6 \
        (Database & enzyme tab).");
    if s.crosslink.reagent == Reagent::Disulfide {
        note(ui, DISULFIDE_NOTE);
    }

    // two crosslink databases: no loop-links (each is within one protein)
    let two_databases = s.two_databases();
    let xl = &mut s.crosslink;
    ui.add_enabled_ui(xl.enabled, |ui| {
        grid(ui, "xl", |ui| {
            row(ui, "Reagent", "Crosslinker used.\n\
                • DSS / BS3: 138.06808 Da, non-cleavable\n• DSG / BS2G: 96.02113 Da, non-cleavable\n\
                • DSSO: 158.00376 Da, MS-cleavable (stubs 54.011 / 103.993 / 85.983)\n\
                • DSBU: 196.08479 Da, MS-cleavable (stubs 85.053 / 111.032)\n\
                • DSAU and DSPU: DSBU's urea with shorter arms (C2, C3): 140.02219 Da (stubs 57.021 / 83.001) and \
                168.05349 Da (stubs 71.037 / 97.016), MS-cleavable\n\
                • cliXlink: 267.05653 Da, MS-cleavable and asymmetric: the plain arm leaves DSSO-like stubs \
                (54.011 / 103.993 / 85.983), the alkyne-tagged arm 163.063 / 213.046 / 195.035\n\
                • EDC / DMTMM: zero-length (-18.01056 Da, the water released when the amide forms); \
                link an amine (K, protein N-term) to a carboxyl (D, E, protein C-term)\n\
                • PhoX (DSPP): 209.97181 Da, non-cleavable; its phosphonic acid enriches crosslinked peptides by IMAC\n\
                • TBDSPP (tBu-PhoX): PhoX with tert-butyl groups that let it into cells; the TFA step before IMAC \
                removes them and leaves PhoX's 209.97181 Da\n\
                • SDA / sulfo-SDA: 82.04186 Da, non-cleavable; the NHS ester takes K, S, T, Y and protein N-termini \
                (Site 1), the diazirine, once UV light makes it a carbene, any residue (Site 2)\n\
                • TG2 (transglutaminase 2): enzymatic, -17.02655 Da (the NH3 released when the isopeptide bond \
                forms); links a lysine (Site 1) to a glutamine (Site 2)\n\
                • Disulfide bond (S-S): -2.01565 Da (the two hydrogens lost), cysteine to cysteine, no linker \
                atoms. Searched as non-cleavable: HCD and CID break the bond seldom, and the ions of a broken bond \
                count as extra evidence (Broken-bond ions). For ETD or EThcD spectra, tick ETD / EThcD spectra.\n\
                MS-cleavable reagents use a fast doublet search that scales to whole proteomes.",
                |ui| {
                    let before = xl.reagent;
                    let r = ComboBox::from_id_salt("reagent")
                        .width(260.0)
                        .height(480.0)
                        .selected_text(library::reagent_text(xl, lib))
                        .show_ui(ui, |ui| {
                            for r in Reagent::ALL {
                                ui.selectable_value(&mut xl.reagent, r, r.label());
                            }
                            library::reagent_menu(ui, xl, lib);
                        })
                        .response;
                    if xl.reagent != before {
                        // Presets bring their chemistry; leaving one restores amine-only sites
                        if let Some((s1, s2)) = xl.reagent.sites() {
                            xl.two_sites = true;
                            xl.site1 = s1;
                            xl.site2 = s2;
                        } else if before.sites().is_some() && xl.reagent != Reagent::Custom {
                            xl.two_sites = false;
                        }
                        // a disulfide links cysteines; leaving it for a preset restores the amines
                        if xl.reagent == Reagent::Disulfide {
                            xl.cysteine_sites();
                        } else if before == Reagent::Disulfide && xl.reagent != Reagent::Custom && xl.reagent.sites().is_none() {
                            xl.residues = "K".into();
                            xl.protein_nterm = true;
                        }
                        xl.reset_stubs();
                        // a preset brings its diagnostic ions; a saved crosslinker (custom) its own
                        if xl.reagent != Reagent::Custom {
                            xl.reset_diagnostic();
                        }
                    }
                    r
                });
            if xl.reagent == Reagent::Custom {
                row(ui, "Linker mass", "Mass the linker adds to the pair of peptides (Da). Example: 138.06808 for DSS; \
                    -18.010565 for a zero-length coupling (one water is lost).",
                    |ui| mass(ui, &mut xl.custom_mass));
                row(ui, "MS-cleavable", "The custom linker breaks in the collision cell and leaves stubs on each peptide. \
                    Enter the stub masses under 'Cleavable linker fragments' below.",
                    |ui| ui.checkbox(&mut xl.custom_cleavable, "cleavable linker with stub masses"));
            }
            let disulfide = xl.reagent == Reagent::Disulfide;
            row(ui, "Reactive groups", "Same: both ends of the linker react with the same residues \
                (homobifunctional NHS esters such as DSS, BS3, DSSO, DSBU).\n\
                Different: each end reacts with another group (heterobifunctional or zero-length reagents \
                such as EDC and DMTMM, which join an amine to a carboxyl). Every link then joins a \
                Site 1 group to a Site 2 group; K-K or D-E links are never reported.\n\
                A disulfide always joins two cysteines.", |ui| {
                ui.add_enabled_ui(!disulfide, |ui| {
                    let r = ui.radio_value(&mut xl.two_sites, false, "same at both ends");
                    r | ui.radio_value(&mut xl.two_sites, true, "different at each end (Site 1 / Site 2)")
                })
                .inner
            });
            if xl.two_sites {
                site_row(ui, "Site 1", "first", &mut xl.site1);
                site_row(ui, "Site 2", "second", &mut xl.site2);
            } else {
                row(ui, "Reactive residues", "Amino acids the linker reacts with. NHS esters (DSS, BS3, DSSO, DSBU): K, \
                    or KSTY to include the weaker side reactions. A disulfide: C, always.",
                    |ui| ui.add_enabled(!disulfide, TextEdit::singleline(&mut xl.residues).desired_width(100.0)));
                row(ui, "Protein N-terminus", "Allow links to the protein N-terminal amine (NHS esters react with it). \
                    Never for a disulfide.",
                    |ui| ui.add_enabled(!disulfide, egui::Checkbox::new(&mut xl.protein_nterm, "link protein N-termini")));
            }
            if disulfide {
                row(ui, "Broken-bond ions", DISULFIDE_IONS_TIP,
                    |ui| ui.checkbox(&mut xl.cleaved_disulfide_ions, "also match the ions of a broken S-S bond (pb, py)"));
                row(ui, "ETD / EThcD spectra", DISULFIDE_ETD_TIP,
                    |ui| ui.checkbox(&mut xl.disulfide_etd, "find each pair from the two peptides ETD releases"));
            }
            let applies = xl.favor_lysine_applies();
            row(ui, "Favor K", "When a K (or the protein N-terminus) and an S, T or Y explain a spectrum equally \
                well, put the link on the K. NHS esters react mostly with amines, and a spectrum without fragment \
                ions between the two residues cannot tell them apart; off, the residue nearer the peptide's \
                N-terminus is taken. Only ties change, never a score. On two HEK293T BS3 runs searched with KSTY, \
                a fifth of the crosslinks had such a tie, and with this on 6 points more of pLink's (K-only) \
                crosslinks were found at its sites.\n\
                Applies to linker ends that react with K and S, T or Y (KSTY); not to K-only residues, EDC or \
                DMTMM, nor to SDA's carbene end. Saved with each crosslinker. On by default.",
                |ui| {
                    let r = ui.add_enabled(applies, egui::Checkbox::new(&mut xl.favor_lysine, "on equal scores, link the K"));
                    if !applies {
                        ui.label(RichText::new("no K vs S/T/Y choice with these sites").weak());
                    }
                    r
                });
            row(ui, "Peptide C-terminal residue", "Allow a link on a peptide's last residue when it is not the \
                protein C-terminus. Normally off: a crosslinked lysine blocks trypsin cleavage. A disulfide blocks \
                no protease, and always allows it.",
                |ui| {
                    if disulfide {
                        let mut on = true;
                        let r = ui.add_enabled(false, egui::Checkbox::new(&mut on, "allow"));
                        ui.label(RichText::new("always, for a disulfide").weak());
                        r
                    } else {
                        ui.checkbox(&mut xl.allow_cterm_residue, "allow")
                    }
                });
            let cleavable = xl.is_cleavable();
            row(ui, "Loop-links", "Also search links with both ends on the same peptide. Not searched for \
                MS-cleavable reagents, nor in a two-database crosslink search (Files tab).", |ui| {
                let r = ui.add_enabled(
                    !cleavable && !two_databases,
                    egui::Checkbox::new(&mut xl.loop_links, "search loop-links"),
                );
                if two_databases {
                    ui.label(RichText::new("off: two-database search").weak());
                }
                r
            });
            if cleavable {
                row(ui, "Complete doublets", "Require a doublet (two stub peaks) of BOTH peptides. Stricter, fewer hits. \
                    Default: a doublet of one peptide (for DSSO: alkene + sulfenic acid, or alkene + thiol); the \
                    partner's mass follows from the precursor, and its stub peaks are counted (stub_peaks) but \
                    not required. Asymmetric linkers always need one stub peak of the partner's own arm.",
                    |ui| ui.checkbox(&mut xl.require_complete_doublets, "require complete doublets"));
            }
            row(ui, "Precursor mass window", "Learn each run's precursor mass error from the confident matches of a \
                first pass, and accept only matches within the central 99% of it. Random matches spread over the \
                whole precursor tolerance, true ones do not, and an uncalibrated run is centred off zero. Matches \
                outside keep their row with q = 1; the log gives each run's window. On by default.",
                |ui| ui.checkbox(&mut xl.precursor_window, "learn it per run"));
            row(ui, "Retention time check", "After the FDR, learn each run's retention time of a crosslinked pair from \
                the residues of its two peptides (from the pairs accepted at 1%; a curve allows for the longest \
                pairs eluting earlier than their residues add up to), and give every pair its predicted retention \
                time and its error (rt_predicted, rt_error in crosslinks.sage.tsv). A match more than 5 robust \
                standard deviations off keeps its row with q = 1. On the ribosome and Cas9 libraries this took a \
                quarter of the false crosslinks out of the lists at 1%, and 3 of 6,887 correct ones. It only removes \
                matches, so it cannot make the FDR estimate optimistic. Needs 100 confident pairs; the log says what \
                it did. On by default.",
                |ui| ui.checkbox(&mut xl.retention_time, "check each pair's retention time"));
            row(ui, "Precursors", "The precursors each MS2 spectrum is searched at. It keeps its best match, and the \
                precursor column of crosslinks.sage.tsv says which one that explains (0 = the instrument's).\n\
                • Found in the MS1 scans (the default): XNova also looks for isotope envelopes inside each \
                isolation window (charges 2 to 8) and searches up to 3 more precursors, as pParse does for pLink. \
                For heavy, highly charged crosslinks the instrument often takes another isotope peak or charge, or \
                several ions are isolated together. On two HEK293T BS3 runs it found 25% more crosslinks at 1% FDR, \
                and the crosslink search took 2.7 times as long. Thermo .raw and mzML files. Bruker .d files keep \
                the instrument's precursor (on Pol II DSSO data the finder gave 13% more crosslink matches but 5% \
                fewer unique crosslinks, for 45% more time and three times the memory); those Bruker gave no charge \
                are searched at the charges their ion mobility allows.\n\
                • The instrument's: the one it picked while acquiring. The fastest.\n\
                • Listed by PepPre or Bullseye: the precursors another program found, run before XNova: PepPre \
                (PepPreIsolated -f tsv, one <run>.precursor.tsv per file) or Crux Bullseye (bullseye.pid.ms2). \
                Each list goes with the spectrum file its name starts with, or its folder is named after. On the \
                same runs PepPre did a little better than XNova's own finder (0.8 points more of pLink's \
                crosslinks at 1%) and searched twice as many precursors.\n\
                Details: CROSSLINKING.md, Precursors.",
                |ui| {
                    ComboBox::from_id_salt("precursors")
                        .width(300.0)
                        .selected_text(precursors_label(xl.precursors))
                        .show_ui(ui, |ui| {
                            for p in PrecursorSource::ALL {
                                ui.selectable_value(&mut xl.precursors, p, precursors_label(p));
                            }
                        })
                        .response
                });
            if xl.precursors == PrecursorSource::File {
                row(ui, "Precursor lists", "The lists, one file or folder per line. A folder brings every .tsv, .csv \
                    and .ms2 file in it and its subfolders (not Bullseye's .no-pid.ms2). PepPre's tables (scan, mz, z), \
                    Bullseye's MS2 files (S and Z lines), or a table with the columns file, scan, mz and charge are \
                    read. A list without a file column belongs to the spectrum file its name starts with \
                    (E5_BS3_DDA.precursor.tsv), or else to the one its folder is named after \
                    (E5_BS3_DDA\\bullseye.pid.ms2).",
                    |ui| {
                        ui.vertical(|ui| {
                            let mut r = ui.add(
                                TextEdit::multiline(&mut xl.precursor_lists)
                                    .desired_rows(2)
                                    .desired_width(380.0)
                                    .hint_text("folders or files, one per line"),
                            );
                            ui.horizontal(|ui| {
                                if ui.button("Add folder…").clicked() {
                                    if let Some(dir) =
                                        rfd::FileDialog::new().set_title("Choose a folder of precursor lists").pick_folder()
                                    {
                                        add_line(&mut xl.precursor_lists, &dir.display().to_string());
                                        r.mark_changed();
                                    }
                                }
                                if ui.button("Add files…").clicked() {
                                    if let Some(files) = rfd::FileDialog::new()
                                        .set_title("Choose precursor lists")
                                        .add_filter("Precursor lists (PepPre .tsv, Bullseye .ms2)", &["tsv", "csv", "ms2"])
                                        .add_filter("All files", &["*"])
                                        .pick_files()
                                    {
                                        for f in files {
                                            add_line(&mut xl.precursor_lists, &f.display().to_string());
                                        }
                                        r.mark_changed();
                                    }
                                }
                            });
                            r
                        })
                        .inner
                    });
            }
            row(ui, "Min peaks per chain", "Each of the two peptides needs at least this many matched fragments. Default 3.",
                |ui| num(ui, &mut xl.min_chain_peaks, 1..=20, 1.0));
            row(ui, "Min linked ions per chain", "Non-cleavable linkers: each peptide needs at least this many matched \
                fragments that carry the linker (ions containing the link site; for loop-links, both sites). They are \
                the direct evidence of the link: without them, a correct peptide carrying any modification of about \
                the linker's mass, or a strong peptide paired with a barely matched partner, is reported as a \
                crosslink. Default 2; 0 turns the check off. MS-cleavable linkers rely on their stub doublets instead, \
                and disulfide pairs searched for ETD on their released peptides.",
                |ui| ui.add_enabled_ui(!cleavable, |ui| num(ui, &mut xl.min_linked_peaks, 0..=20, 1.0)).inner);
            row(ui, "Heavy fragments", FRAGMENT_ISOTOPES_TIP, |ui| {
                let mut on = xl.fragment_isotopes_on();
                let r = ui.checkbox(&mut on, "also match their isotope peaks");
                if r.changed() {
                    xl.fragment_isotopes = Some(on);
                }
                r
            });
            row(ui, "Linear search", "Before the crosslink search, also run an ordinary linear peptide search on \
                the same spectra and database, giving the usual bottom-up results next to crosslinks.sage.tsv: \
                results.sage.tsv (PSMs, with peptide, protein and protein-group FDR), peptides.sage.tsv and \
                proteins.sage.tsv (peptides at 1% FDR and their protein groups); LFQ / TMT tables follow the \
                Quantification tab, the pin file and HTML report the Scoring & output tab. It uses the crosslink \
                search's database settings (e.g. \
                minimum peptide mass 350 Da). Unlinked peptides, mono-links and the seeds of crosslinks all show \
                up here. On by default; each spectrum file is read once for both searches.",
                |ui| ui.checkbox(&mut xl.linear_search, "also run a linear peptide search (peptide and protein reports)"));
            row(ui, "Proteins for crosslinks", "For whole-proteome FASTA files. The linear search runs on every \
                spectrum file first; the crosslink search then searches only the proteins with a target peptide at \
                1% FDR (PSM and peptide level) in it, instead of the whole FASTA (a peptide shared by several \
                proteins brings them all). Those proteins are written to LinearProteins.fasta with their FASTA \
                headers, each once. Far fewer peptide pairs to try, so a proteome-scale crosslink search is faster \
                and needs less memory; a crosslink of a protein with no linear peptide is missed, the crosslink FDR \
                is over the smaller database, and each spectrum file is read twice. Needs the linear search.",
                |ui| ui.add_enabled(
                    xl.linear_search,
                    egui::Checkbox::new(&mut xl.linear_proteins, "only those the linear search finds (LinearProteins.fasta)"),
                ));
            row(ui, "Spectra for crosslinks", "The linear search runs on every spectrum file first; the crosslink \
                search then leaves out every MS2 spectrum whose best linear match is a target peptide at 1% FDR: \
                a spectrum a linear peptide explains is taken not to be a crosslink. Fewer spectra to search, so \
                the crosslink search is faster; how much depends on the share of spectra the linear search \
                identifies. A crosslink spectrum that a linear peptide also explains (one of the linear search's \
                1% false matches, or a chimeric spectrum) is not searched for crosslinks. With or without \
                'Proteins for crosslinks'; each spectrum file is read twice. Needs the linear search.",
                |ui| ui.add_enabled(
                    xl.linear_search,
                    egui::Checkbox::new(&mut xl.skip_linear_spectra, "only those without a linear peptide match at 1% FDR"),
                ));
            row(ui, "Multivalent crosslinks", "Also search species held together by two or more linkers, up to the \
                number set here (2-4 linkers per species): several links between two peptides (a2b), chains and \
                branches of three or more peptides (a1b1c, a1b,b1c,b1d), and copies of one peptide (a2a, a1a1b, as \
                at a homodimer interface). Non-cleavable linkers: each peptide's ions carry whatever hangs off its \
                link residues, and every peptide needs its own linker-carrying ions. MS-cleavable linkers (DSSO, \
                DSBU, cliXlink): every linker breaks, each peptide keeps a stub on each link residue and must show \
                its peptide + stubs peaks (doublets, triplets); pieces freed by a single broken linker (b1c + stub) \
                tell the arrangement (topology_peaks). Written to crosslinks.sage.tsv as link_type 'multivalent' \
                with their topology and species, with their own FDR. The search space grows steeply: only for \
                small protein sets.",
                |ui| {
                    ui.horizontal(|ui| {
                        let mut r = ui.checkbox(&mut xl.multivalent, "search multivalent crosslinks");
                        if xl.multivalent {
                            ui.label("max linkers per species");
                            r |= num(ui, &mut xl.valency, 2..=sage_core::crosslink::MAX_VALENCY, 1.0);
                        }
                        r
                    })
                    .inner
                });
            let labelled_ok = !xl.is_cleavable() && xl.reagent != Reagent::Disulfide;
            row(ui, "Isotope-labelled linker", "Quantitative crosslinking with a light and a heavy (deuterated) form \
                of the linker, e.g. BS3-d0/d4: the two samples are crosslinked with one form each and mixed. Every \
                crosslink, loop-link and multivalent species is then searched with either form (each link is one \
                linker molecule; a multivalent species all light or all heavy), so the search takes twice as long, \
                and both forms of each identified species are traced in MS1 and quantified as SILAC channels are \
                (Quantification tab: Re-quantify, Min channel correlation, Min scans, Min isotopes; MS1 peak \
                tracing). crosslinks.sage.tsv gets a linker_label column (light, heavy); the ratios go to \
                crosslinks.linker_labels.tsv, crosslinks_linker_labels_residue_pairs.tsv and \
                crosslinks_linker_labels_protein_pairs.tsv. Heavy forms: d4 +4.02511 Da (BS3-d4, BS2G-d4), \
                d12 +12.07532 Da (DSS-d12). Non-cleavable linkers only. Monolinks: add the heavy form's monolink \
                masses as variable modifications to identify them too (they are not quantified as pairs).",
                |ui| {
                    ui.add_enabled_ui(labelled_ok, |ui| {
                        ui.horizontal(|ui| {
                            let mut r = ui.checkbox(&mut xl.heavy_linker, "search and quantify a heavy form");
                            if xl.heavy_linker {
                                let d = sage_core::crosslink::DEUTERIUM_SHIFT as f64;
                                for (label, shift) in [("d4", 4.0 * d), ("d12", 12.0 * d)] {
                                    let on = (xl.heavy_shift - shift).abs() < 1e-4;
                                    if ui.selectable_label(on, label).clicked() {
                                        xl.heavy_shift = shift;
                                        r.mark_changed();
                                    }
                                }
                                ui.label("+");
                                r |= theme::number(ui, &mut xl.heavy_shift, 0.001..=50.0, 0.001, |d| d.max_decimals(5));
                                ui.label("Da");
                            }
                            r
                        })
                        .inner
                    })
                    .inner
                });
            if !labelled_ok {
                xl.heavy_linker = false;
            }
        });
        if xl.multivalent {
            let warn = theme::status_of(ui).warn;
            ui.label(RichText::new(format!("⚠ {}", settings::multivalent_warning(xl.valency))).color(warn));
            ui.add_space(4.0);
        }
        if xl.reagent == Reagent::Disulfide && xl.disulfide_etd {
            let warn = theme::status_of(ui).warn;
            ui.label(RichText::new(format!("⚠ {DISULFIDE_ETD_WARNING}")).color(warn));
            ui.add_space(4.0);
        }

        if xl.is_cleavable() {
            stub_masses(ui, xl);
        }
        linker_diagnostic_ions(ui, xl);
        library::linker_panel(ui, xl, lib, ed);

        heading(ui, "Non-cleavable search engine");
        if xl.is_cleavable() {
            note(ui, "MS-cleavable reagents always use the CPU doublet search; these settings are ignored.");
        } else if xl.reagent == Reagent::Disulfide && xl.disulfide_etd {
            note(ui, "The ETD / EThcD disulfide search always runs on the CPU; these settings are ignored.");
        }
        grid(ui, "xl_backend", |ui| {
            row(ui, "Backend", "How non-cleavable crosslinks are searched:\n\
                • cpu (default): seed search + partner lookup; validated, and the faster for whole proteomes (above about 250,000 peptides, some 600 proteins)\n\
                • reflect: chain reflection on the CPU; reference for the GPU, slow\n\
                • gpu: chain reflection on the graphics card, in batches of spectra; 10-40x faster than cpu for complexes and small databases (needs a sage.exe with GPU support, the default)\n\
                • auto: gpu for databases up to 250,000 peptides when a real GPU is available, otherwise cpu",
                |ui| {
                    ComboBox::from_id_salt("backend")
                        .selected_text(xl.backend.key())
                        .show_ui(ui, |ui| {
                            for b in Backend::ALL {
                                ui.selectable_value(&mut xl.backend, b, b.key());
                            }
                        })
                        .response
                });
            row(ui, "Seed candidates", "cpu backend: linear peptides per spectrum used as seeds to find partners. \
                Default 30; also the number of pairs rescored exactly by reflect/gpu.",
                |ui| num(ui, &mut xl.candidates, 1..=1000, 1.0));
            row(ui, "Chain survivors", "reflect/gpu backends: peptides kept per spectrum after the per-chain filter. \
                Default 20000; raise it if you suspect missed links, lower it for speed.",
                |ui| num(ui, &mut xl.chain_survivors, 100..=1_000_000, 1000.0));
        });
    });
}

/// Residues and protein termini one end of a heterobifunctional linker reacts with
fn site_row(ui: &mut Ui, label: &str, end: &str, site: &mut settings::Site) {
    let tip = format!(
        "What the {end} end of the linker reacts with: one-letter residue codes plus, optionally, the \
         protein termini.\nEDC / DMTMM: Site 1 = K + protein N-terminus (amines), \
         Site 2 = DE + protein C-terminus (carboxyls)."
    );
    row(ui, label, &tip, |ui| {
        let mut r = ui.add(TextEdit::singleline(&mut site.residues).hint_text("e.g. K").desired_width(80.0));
        r |= ui.checkbox(&mut site.protein_nterm, "protein N-terminus");
        r | ui.checkbox(&mut site.protein_cterm, "protein C-terminus")
    });
}

/// Fragment (stub) masses an MS-cleavable linker leaves on each peptide, with
/// the doublet spacing and mass balance they imply
fn stub_masses(ui: &mut Ui, xl: &mut settings::Crosslink) {
    heading(ui, "Cleavable linker fragments");
    note(ui, "When the linker breaks in the collision cell, each peptide keeps a short or a long stub, so it \
        appears as a doublet. Preset values are filled in; edit them for a modified reagent or another stub form.");
    grid(ui, "xl_stubs", |ui| {
        if xl.reagent == Reagent::Custom {
            row(ui, "Asymmetric", "The two ends of the linker differ (e.g. cliXlink, where one arm carries an \
                alkyne tag), so each arm leaves its own short / long stubs. A cleavage leaves one arm's short stub \
                on one peptide and the other arm's long stub on its partner.",
                |ui| ui.checkbox(&mut xl.asymmetric, "the two arms leave different stubs"));
        }
        let two = xl.has_second_arm();
        let arm1 = if two { "Arm 1: " } else { "" };
        row(ui, &format!("{arm1}Short stub"), "Lighter remnant left on a peptide (Da). DSSO: alkene 54.01056; \
            DSBU: butyl amine 85.05276; cliXlink arm 1: alkene 54.01056.",
            |ui| mass(ui, &mut xl.stub_short));
        row(ui, &format!("{arm1}Long stub"), "Heavier remnant left on the other side of the cleaved bond (Da). \
            DSSO: sulfenic acid 103.99320; DSBU: butyl isocyanate 111.03203; cliXlink arm 1: sulfenic acid 103.99320.",
            |ui| mass(ui, &mut xl.stub_long));
        row(ui, &format!("{arm1}Additional stubs"), "Other observed stub forms, comma separated, used when scoring \
            each peptide. DSSO / cliXlink arm 1: thiol 85.98264 (the sulfenic acid minus water). Leave empty for none.",
            |ui| ui.add(TextEdit::singleline(&mut xl.stub_alt).hint_text("e.g. 85.98264").desired_width(200.0)));
        row(ui, &format!("{arm1}Doublet spacing"), "long - short: the mass gap between the two peaks of every \
            stub-peptide doublet on this arm.",
            |ui| ui.label(format!("{:.5} Da", xl.stub_long - xl.stub_short)));
        if two {
            row(ui, "Arm 2: Short stub", "Lighter remnant of the second arm (Da). cliXlink: alkyne-tagged alkene 163.06333.",
                |ui| mass(ui, &mut xl.stub2_short));
            row(ui, "Arm 2: Long stub", "Heavier remnant of the second arm (Da). cliXlink: alkyne-tagged sulfenic acid 213.04596.",
                |ui| mass(ui, &mut xl.stub2_long));
            row(ui, "Arm 2: Additional stubs", "Other stub forms of the second arm, comma separated. \
                cliXlink: alkyne-tagged thiol 195.03540. Leave empty for none.",
                |ui| ui.add(TextEdit::singleline(&mut xl.stub2_alt).hint_text("e.g. 195.0354").desired_width(200.0)));
            row(ui, "Arm 2: Doublet spacing", "long - short of the second arm.",
                |ui| ui.label(format!("{:.5} Da", xl.stub2_long - xl.stub2_short)));
        }
        let linker = xl.linker_mass();
        let ok = theme::status_of(ui).ok;
        let bad = theme::status_of(ui).bad;
        let sums = if two {
            vec![
                ("arm 1 short + arm 2 long", xl.stub_short + xl.stub2_long),
                ("arm 2 short + arm 1 long", xl.stub2_short + xl.stub_long),
            ]
        } else {
            vec![("short + long", xl.stub_short + xl.stub_long)]
        };
        row(ui, "Mass balance", "A cleavage splits the linker into a short and a long stub, so short + long \
            (for an asymmetric linker: each arm's short stub + the other arm's long stub) must equal the linker \
            mass, or the search will not start.", |ui| {
            ui.vertical(|ui| {
                for (what, sum) in sums {
                    let (text, color) = if (sum - linker).abs() <= 1e-3 {
                        (format!("{what} = {sum:.5} Da = linker mass ✔"), ok)
                    } else {
                        (format!("{what} = {sum:.5} Da ≠ linker mass {linker:.5} Da"), bad)
                    };
                    ui.label(RichText::new(text).color(color));
                }
            })
            .response
        });
        if xl.reagent.is_cleavable() {
            let name = match xl.reagent {
                Reagent::Clixlink => "cliXlink".to_string(),
                r => r.key().to_ascii_uppercase(),
            };
            row(ui, "Defaults", "Restore the preset stub masses of the selected reagent.", |ui| {
                let r = ui.add_enabled(xl.stubs_edited(), egui::Button::new(format!("Reset to {name} values")));
                if r.clicked() {
                    xl.reset_stubs();
                }
                r
            });
        }
    });
}

/// The crosslinker's diagnostic ions: peaks it leaves besides the peptides'
/// backbone ions, looked for in the spectrum of every reported match (never
/// required), with an optional bonus to the match's FDR score
fn linker_diagnostic_ions(ui: &mut Ui, xl: &mut settings::Crosslink) {
    use sage_core::crosslink::{LinkerIon, LinkerIonKind};
    heading(ui, "Diagnostic ions");
    note(ui, "Peaks the crosslinker leaves besides the peptides' backbone ions, such as the lysine immonium ion \
        carrying the linker (Steigenberger et al. 2019). XNova looks for them in the spectrum of every match it \
        reports: the diagnostic_ions column, and violet peaks in the annotated spectra. A spectrum without them \
        keeps its match. Preset values are filled in; add the masses you know for your reagent.");
    grid(ui, "xl_diagnostic_options", |ui| {
        row(ui, "Use in scoring", "On: when a diagnostic ion is found in a match's spectrum, its bonus is added to that \
            match's FDR score (the weaker peptide's score). Targets and decoys get it alike, so the FDR stays valid, \
            and a match whose spectrum lacks the ions keeps its score.\n\
            Off: the ions are still found, written to the diagnostic_ions column and drawn in the annotated spectra, \
            and no score changes.\n\
            The presets give a bonus only where it was measured to help (about 1% more crosslinks at the same false \
            share): IM-NH3 of DSS, BS3, DSG and BS2G, and K+thiol-NH3 of DSSO and cliXlink.",
            |ui| ui.checkbox(&mut xl.diagnostic_scoring, "add the bonus of the ions found to the FDR score"));
    });
    const NAME_TIP: &str = "Name of the ion. When XNova finds the ion in a match's spectrum, it writes this name to \
        the diagnostic_ions column of crosslinks.sage.tsv (and the Diagnostic ions column of crosslinks_CSMs.csv), and \
        labels the peak with it, in violet, in the annotated spectra. Keep it short and unique, e.g. M3 or IM-NH3.";
    const MASS_TIP: &str = "The mass XNova looks for, read according to Kind:\n\
        • ion (m/z): the m/z of the singly charged ion, the sum of its atoms' masses minus one electron (0.000549 Da). \
        It is looked up in each spectrum's raw peaks, before deisotoping and the cut to the most intense peaks, \
        within the fragment tolerance.\n\
        • partner + mass: a neutral mass added to the other peptide of the pair. For each of the two peptides, XNova \
        looks for the other peptide + this mass at charges 1 to the precursor's charge minus 1, among the peaks the \
        scoring keeps. It may be negative (-17.0265 for a loss of NH3).";
    const KIND_TIP: &str = "What kind of peak the ion is:\n\
        • ion (m/z): a peak at a fixed m/z, whatever the peptides, such as the lysine immonium ion carrying the \
        linker (M1 to M3). It says that a linked lysine is in the spectrum, not which pair; in a crosslinked lysate \
        such peaks are in most spectra.\n\
        • partner + mass: a peak that carries a whole peptide of the pair, such as the lysine immonium of one peptide \
        still linked to the other (IM). It is found only when the match has the right peptide masses, so it \
        supports that match over others of other masses.";
    const BONUS_TIP: &str = "Added to the match's FDR score (its weaker peptide's score) when this ion is found in \
        its spectrum and Use in scoring is on, for targets and decoys alike, so the FDR stays valid. A spectrum \
        without the ion keeps its match and its score.\n\
        0: the ion is found and shown only.\n\
        The presets give a bonus only where it was measured to help: 4 for IM-NH3 (DSS, BS3, DSG, BS2G) and 3 for \
        K+thiol-NH3 (DSSO, cliXlink). A bonus for a peak that is common in every spectrum (M1, M2) only lets more \
        false matches through.";
    const DESCRIPTION_TIP: &str = "What the mass is (its structure, formula or source), for you and whoever reads the \
        settings. It is saved with the crosslinker and shown when you hover over the ion in the legend of the \
        annotated spectra. It does not change the search.";
    // a field with its whole text under the explanation, as long text may not fit
    let with_text = |tip: &str, text: &str| if text.trim().is_empty() { tip.to_string() } else { format!("{tip}\n\nNow: {text}") };
    let kinds = [
        (LinkerIonKind::Ion, "ion (m/z)", "A peak at this m/z, whatever the peptides (e.g. M3 at 305.2224)."),
        (
            LinkerIonKind::Partner,
            "partner + mass",
            "A peak of the other peptide plus this neutral mass, at charges 1 to the precursor's - 1 (e.g. the \
             lysine immonium still linked to the whole other peptide). It tests the masses of the two peptides.",
        ),
    ];
    let mut remove = None;
    if !xl.diagnostic_ions.is_empty() {
        let height = ui.spacing().interact_size.y;
        egui::Grid::new("xl_diagnostic_ions").num_columns(6).spacing([10.0, 4.0]).striped(true).show(ui, |ui| {
            ui.label(theme::bold("Name")).on_hover_text(NAME_TIP);
            ui.label(theme::bold("Mass")).on_hover_text(MASS_TIP);
            ui.label(theme::bold("Kind")).on_hover_text(KIND_TIP);
            ui.label(theme::bold("Bonus")).on_hover_text(BONUS_TIP);
            ui.label(theme::bold("Description")).on_hover_text(DESCRIPTION_TIP);
            ui.label("");
            ui.end_row();
            for (i, ion) in xl.diagnostic_ions.iter_mut().enumerate() {
                // fixed sizes: in a grid a text field only gets its column's
                // width of the frame before, which would never grow
                let field = ui.add_sized([170.0, height], TextEdit::singleline(&mut ion.name));
                field.on_hover_text(with_text(NAME_TIP, &ion.name));
                theme::number(ui, &mut ion.mass, -50.0..=5000.0, 1.0, |d| d.min_decimals(4).max_decimals(5))
                    .on_hover_text(MASS_TIP);
                egui::ComboBox::from_id_salt(("xl_diagnostic_kind", i))
                    .selected_text(kinds.iter().find(|k| k.0 == ion.kind).map_or("ion (m/z)", |k| k.1))
                    .show_ui(ui, |ui| {
                        for (kind, label, tip) in kinds {
                            ui.selectable_value(&mut ion.kind, kind, label).on_hover_text(tip);
                        }
                    })
                    .response
                    .on_hover_text(KIND_TIP);
                theme::number(ui, &mut ion.bonus, -20.0..=20.0, 1.0, |d| d.max_decimals(2)).on_hover_text(BONUS_TIP);
                let field = ui.add_sized(
                    [500.0, height],
                    TextEdit::singleline(&mut ion.description).hint_text("what the mass is"),
                );
                field.on_hover_text(with_text(DESCRIPTION_TIP, &ion.description));
                if ui
                    .small_button("✖")
                    .on_hover_text("Remove this ion from the crosslinker's list (Reset brings a preset's ions back).")
                    .clicked()
                {
                    remove = Some(i);
                }
                ui.end_row();
            }
        });
    } else {
        ui.label(RichText::new("No diagnostic ions.").weak());
    }
    if let Some(i) = remove {
        xl.diagnostic_ions.remove(i);
    }
    let unusable: Vec<String> = xl
        .diagnostic_ions
        .iter()
        .filter(|i| i.name.trim().is_empty() || !(i.mass > 0.0 || (i.kind == LinkerIonKind::Partner && i.mass > -50.0)))
        .map(|i| if i.name.trim().is_empty() { "an ion without a name".to_string() } else { i.name.clone() })
        .collect();
    if !unusable.is_empty() {
        let bad = theme::status_of(ui).bad;
        ui.label(RichText::new(format!("✖ Give each ion a name and an m/z above 0: {}", unusable.join(", "))).color(bad));
    }
    ui.horizontal(|ui| {
        let full = xl.diagnostic_ions.len() >= 32;
        if ui
            .add_enabled(!full, egui::Button::new("Add an ion"))
            .on_hover_text("Add a row for another mass (at most 32). Give it a name, a mass and its kind; with a bonus \
                of 0 it is found and shown without changing any score.")
            .clicked()
        {
            xl.diagnostic_ions.push(LinkerIon {
                name: format!("D{}", xl.diagnostic_ions.len() + 1),
                mass: 0.0,
                kind: LinkerIonKind::Ion,
                bonus: 0.0,
                description: String::new(),
            });
        }
        if xl.reagent != Reagent::Custom {
            let name = match xl.reagent {
                Reagent::Clixlink => "cliXlink".to_string(),
                Reagent::Phox => "PhoX".to_string(),
                r => r.key().to_ascii_uppercase(),
            };
            if ui
                .add_enabled(xl.diagnostic_edited(), egui::Button::new(format!("Reset to {name} values")))
                .on_hover_text("Put back the preset's diagnostic ions (names, masses, kinds, bonuses and descriptions), \
                    dropping your changes to them.")
                .clicked()
            {
                xl.reset_diagnostic();
            }
        }
    });
}

/// `(fill, border)` of the Progress tab: pulsing orange while the search runs,
/// green when it finished, red when it failed, grey when cancelled. The fill
/// is a translucent tint of the border colour (stronger when the tab is open),
/// so the label stays readable in both themes.
fn progress_tab_colors(ui: &Ui, state: progress::State, selected: bool) -> (Color32, Color32) {
    let (color, pulse) = match state {
        progress::State::Running => {
            let t = ui.ctx().input(|i| i.time) as f32;
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(33));
            (Color32::from_rgb(235, 140, 30), 0.5 + 0.5 * (t * std::f32::consts::TAU / 1.4).sin())
        }
        progress::State::Finished => (theme::status_of(ui).ok, 1.0),
        progress::State::Failed => (theme::status_of(ui).bad, 1.0),
        progress::State::Cancelled => (Color32::GRAY, 1.0),
    };
    let tint = if selected { 0.38 } else { 0.24 };
    (
        color.gamma_multiply(tint * (0.45 + 0.55 * pulse)),
        color.gamma_multiply(0.3 + 0.7 * pulse),
    )
}

fn human_size(bytes: u64) -> String {
    match bytes {
        b if b >= 1 << 30 => format!("{:.1} GB", b as f64 / (1u64 << 30) as f64),
        b if b >= 1 << 20 => format!("{:.1} MB", b as f64 / (1u64 << 20) as f64),
        b if b >= 1 << 10 => format!("{:.0} KB", b as f64 / 1024.0),
        b => format!("{b} B"),
    }
}

/// The running search, watched for the log's notes: how many lines it had
/// and since when nothing came, the notes made, the log saved at its end
struct Watch {
    lines: usize,
    quiet_since: std::time::Instant,
    quiet_noted: bool,
    usage_noted: std::time::Instant,
    saved: bool,
    /// Saved again after the figures' notes: without a second note
    save_quietly: bool,
}

impl Default for Watch {
    fn default() -> Self {
        let now = std::time::Instant::now();
        Watch { lines: 0, quiet_since: now, quiet_noted: false, usage_noted: now, saved: false, save_quietly: false }
    }
}

/// Screenshots of settings tabs, rendered off-screen:
/// `SAGE_GUI_FIGURES=<folder> cargo test -p sage-gui screenshots -- --ignored`
#[cfg(test)]
mod explorer_tests {
    use super::*;

    /// A large experiment's explorer is told apart by its head
    #[test]
    fn explorer_pages_that_read_a_folder() {
        let dir = std::env::temp_dir().join(format!("xnova-explorer-mode-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let page = dir.join("explorer.html");
        std::fs::write(&page, "<!doctype html><head><meta name=\"xnova-data\" content=\"folder\"></head>").unwrap();
        assert!(explorer_reads_folder(&page));
        std::fs::write(&page, "<!doctype html><head><meta name=\"xnova-data\" content=\"embedded\"></head>").unwrap();
        assert!(!explorer_reads_folder(&page));
        assert!(!explorer_reads_folder(&dir.join("missing.html")));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A results page's address for the web browser: spaces and # escaped
    #[test]
    fn file_urls_for_the_browser() {
        assert_eq!(
            file_url(Path::new("C:\\Users\\me\\My results #1\\explorer.html")),
            "file:///C:/Users/me/My%20results%20%231/explorer.html"
        );
    }
}

#[cfg(test)]
mod screenshots {
    use super::*;
    use egui_kittest::Harness;

    #[test]
    #[ignore]
    fn screenshots() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let mut s = Settings::default();
        s.crosslink.enabled = true;
        s.crosslink.multivalent = true;
        s.crosslink.valency = 3;
        s.labels.enabled = true;
        s.labels.set(settings::LabelPreset::SilacTriplex);
        s.fasta = "C:/Users/vahen/source/repos/XNova/tests/PolII_Complex.fasta".into();
        s.labelled_proteins.insert("sp|P08518|RPB2_YEAST".into(), sage_core::labelled::Isotope::N15);
        s.labelled_proteins.insert("sp|P04050|RPB1_YEAST".into(), sage_core::labelled::Isotope::C13N15);
        let tabs: [(&str, fn(&mut Ui, &mut Settings)); 4] = [
            ("database", database_tab),
            ("scoring", scoring_tab),
            ("crosslinking", |ui, s| crosslink_tab(ui, s, &mut library::Library::default(), &mut Default::default())),
            ("quantification", |ui, s| {
                quant_tab(ui, s);
            }),
        ];
        for (name, tab) in tabs {
            let mut settings = s.clone();
            // fonts take effect on the frame after they are set: draw from the second
            let mut installed = false;
            let mut harness = Harness::builder()
                .with_size(egui::vec2(980.0, 1900.0))
                .build_ui(move |ui| {
                    if !installed {
                        theme::install(ui.ctx(), false);
                        installed = true;
                        return;
                    }
                    egui::ScrollArea::vertical().show(ui, |ui| {
                        ui.horizontal(|ui| {
                            for t in ["Files", "Database & enzyme", "Crosslinking"] {
                                let _ = ui.selectable_label(t == "Crosslinking", theme::bold(t));
                            }
                        });
                        tab(ui, &mut settings)
                    });
                });
            harness.run();
            let image = harness.render().expect("render");
            let path = out.join(format!("gui_{name}.png"));
            image.save(&path).unwrap();
            println!("{}", path.display());
        }

        // the Files tab: with and without two crosslink databases
        for (name, two) in [("files", false), ("files_two_databases", true)] {
            let mut settings = s.clone();
            if two {
                settings.database_1 = "C:\\db\\PolII_core.fasta".into();
                settings.database_2 = "C:\\db\\TFIIH.fasta".into();
            }
            let mut app: Option<SageGui> = None;
            let mut harness = Harness::builder()
                .with_size(egui::vec2(980.0, 700.0))
                .build_ui(move |ui| {
                    let Some(app) = app.as_mut() else {
                        theme::install(ui.ctx(), false);
                        let mut new = SageGui::new(ui.ctx());
                        new.s = settings.clone();
                        app = Some(new);
                        return;
                    };
                    egui::ScrollArea::vertical().show(ui, |ui| app.files_tab(ui));
                });
            harness.run();
            let path = out.join(format!("gui_{name}.png"));
            harness.render().expect("render").save(&path).unwrap();
            println!("{}", path.display());
        }
    }

    /// An old sage.exe set to run (`SAGE_GUI_OLD_SAGE`, e.g. garlic 1.0.0):
    /// sage-gui asks its version and says it is not this release's, under
    /// its field and at Run, and that it is not the one beside sage-gui (as
    /// the test binary's): `gui_old_sage.png` in `SAGE_GUI_FIGURES`
    #[test]
    #[ignore]
    fn old_sage_exe_is_reported() {
        let old = std::env::var("SAGE_GUI_OLD_SAGE").expect("set SAGE_GUI_OLD_SAGE");
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let mut app: Option<SageGui> = None;
        let mut checks = Vec::new();
        let mut harness = Harness::builder()
            .with_size(egui::vec2(1100.0, 1700.0))
            .build_ui(|ui| {
                let Some(app) = app.as_mut() else {
                    theme::install(ui.ctx(), false);
                    let mut new = SageGui::new(ui.ctx());
                    new.s = Settings::default();
                    new.sage_exe = old.clone();
                    checks = new.sage_checks();
                    app = Some(new);
                    return;
                };
                egui::ScrollArea::vertical().show(ui, |ui| app.files_tab(ui));
            });
        // (a spinner keeps repainting: a set number of frames)
        harness.run_steps(6);
        let path = out.join("gui_old_sage.png");
        harness.render().expect("render").save(&path).unwrap();
        drop(harness);
        for (is_error, message) in &checks {
            println!("{} {message}", if *is_error { "ERROR" } else { "warning" });
        }
        assert!(checks.iter().any(|(e, m)| *e && m.contains(&format!("but this sage-gui is version {}", env!("CARGO_PKG_VERSION")))));
        assert!(checks.iter().any(|(e, m)| !*e && m.contains("next to sage-gui.exe")), "said it is not the one beside sage-gui");
        println!("{}", path.display());
    }

    /// The motif and neutral-loss boxes keep their width in the Modifications
    /// table, under headings narrower than they are; a plain text box there
    /// stays as narrow as its heading (the motif box showed "mot")
    #[test]
    fn text_boxes_in_a_table_keep_their_width() {
        let (mut plain, mut motif, mut loss, mut rule) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut harness = Harness::builder().with_size(egui::vec2(900.0, 200.0)).build_ui(|ui| {
            egui::Grid::new("table").show(ui, |ui| {
                for heading in ["Plain", "Site rule", "Loss"] {
                    ui.label(heading);
                }
                ui.end_row();
                let (mut text, mut position, mut losses) = (String::new(), settings::SitePosition::Anywhere, String::new());
                plain.push(ui.add(TextEdit::singleline(&mut text).hint_text("motif, e.g. N-{P}-[ST]").desired_width(MOTIF_WIDTH)).rect.width());
                let r = site_rule_ui(ui, "rule", &mut position, &mut text, false);
                rule.push(r.rect.width());
                loss.push(neutral_loss_ui(ui, &mut losses).rect.width());
                ui.end_row();
                // the motif box alone, in a cell of its own
                ui.label("");
                motif.push(text_box(ui, TextEdit::singleline(&mut text), MOTIF_WIDTH).rect.width());
                ui.end_row();
            });
        });
        harness.run_steps(4);
        drop(harness);
        // (a text box's response is its inside, without its 4-point margins)
        let inside = |width: f32| width - 8.0;
        assert!(plain.iter().all(|w| *w < 60.0), "a plain text box stays narrow: {plain:?}");
        assert!(motif.iter().all(|w| (w - inside(MOTIF_WIDTH)).abs() < 0.5), "{motif:?}");
        assert!(loss.iter().all(|w| (w - inside(LOSS_WIDTH)).abs() < 0.5), "{loss:?}");
        assert!(rule.iter().all(|w| *w >= 95.0 + MOTIF_WIDTH), "the position menu and the motif box: {rule:?}");
    }

    /// The window grows to the widest and the tallest tab, within the screen,
    /// centred there, and never shrinks
    #[test]
    fn window_fits_the_tabs() {
        let window = egui::vec2(1040.0, 780.0);
        assert_eq!(fitted_window(window, egui::vec2(150.0, -20.0), None), (egui::vec2(1198.0, 780.0), None));
        assert_eq!(fitted_window(window, egui::vec2(-5.0, 100.0), None), (egui::vec2(1040.0, 888.0), None));
        let (size, at) = fitted_window(window, egui::vec2(150.0, 100.0), Some(egui::vec2(1920.0, 1080.0)));
        assert_eq!(size, egui::vec2(1198.0, 888.0));
        assert_eq!(at, Some(egui::pos2(361.0, 66.0)));
        // a small screen: as wide and tall as it allows, never smaller than before
        let (size, at) = fitted_window(window, egui::vec2(400.0, 400.0), Some(egui::vec2(1280.0, 720.0)));
        assert_eq!(size, egui::vec2(1260.0, 780.0));
        assert_eq!(at, Some(egui::pos2(10.0, 0.0)));
    }

    /// At start-up the tabs are measured in the default window, and the
    /// Modifications table, with its motif and neutral-loss boxes, is wider
    #[test]
    fn start_up_measures_the_widest_tab() {
        let mut app: Option<SageGui> = None;
        let mut overflow = egui::Vec2::ZERO;
        let mut harness = Harness::builder().with_size(egui::vec2(1040.0, 780.0)).build(|ctx| {
            let Some(app) = app.as_mut() else {
                theme::install(ctx, false);
                let mut new = SageGui::new(ctx);
                new.s = Settings::default();
                app = Some(new);
                return;
            };
            app.draw(ctx);
            overflow = app.overflow;
        });
        harness.run_steps(FIT_STEPS + 2);
        drop(harness);
        assert!(app.as_ref().is_some_and(|a| a.fit_step >= FIT_STEPS), "every tab was measured");
        assert!(overflow.x > 0.0 && overflow.x < 400.0, "the Modifications table: {overflow:?}");
    }

    /// The whole window (toolbar, tabs, settings, Run button) in the light and
    /// dark themes, on the Files, Crosslinking and Scoring & output tabs:
    /// `SAGE_GUI_FIGURES=<folder> cargo test -p sage-gui window_previews -- --ignored`
    #[test]
    #[ignore]
    fn window_previews() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests");
        let results = std::env::temp_dir().join("xnova_window_preview");
        std::fs::create_dir_all(&results).unwrap();
        let mut s = Settings::default();
        s.fasta = tests.join("Q99536.fasta").to_string_lossy().into_owned();
        s.spectra = vec![tests.join("LQSRPAAPPAPGPGQLTLR.mzML").to_string_lossy().into_owned()];
        s.output_directory = results.to_string_lossy().into_owned();
        s.crosslink.enabled = true;
        s.crosslink.multivalent = true;
        s.crosslink.valency = 3;
        for dark in [false, true] {
            for (tab, name) in [(Tab::Files, "files"), (Tab::Crosslink, "crosslinking"), (Tab::Scoring, "scoring")] {
                let settings = s.clone();
                let mut app: Option<SageGui> = None;
                let mut harness = Harness::builder()
                    .with_size(egui::vec2(1040.0, 780.0))
                    .with_pixels_per_point(1.5)
                    .build(move |ctx| {
                        // fonts take effect on the frame after they are set: draw from the second
                        let Some(app) = app.as_mut() else {
                            theme::install(ctx, dark);
                            let mut new = SageGui::new(ctx);
                            new.s = settings.clone();
                            // (new() restores the saved theme: override it)
                            new.dark = dark;
                            theme::set_dark(ctx, dark);
                            new.tab = tab;
                            // the window is already sized: skip the start-up measuring
                            new.fit_step = FIT_STEPS;
                            app = Some(new);
                            return;
                        };
                        app.draw(ctx);
                    });
                harness.run_steps(6);
                let theme = if dark { "dark" } else { "light" };
                let path = out.join(format!("window_{name}_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }
    }

    /// The FASTA fields' Download window (UniProt's proteomes now, else the
    /// cached ones): the organisms and options, then where the file goes, light
    /// and dark: `SAGE_GUI_FIGURES=<folder> cargo test -p sage-gui fasta_download_previews -- --ignored`
    #[test]
    #[ignore]
    fn fasta_download_previews() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let catalog = databases::picture_catalog();
        println!("release {:?}: {} proteomes", catalog.release, catalog.proteomes.len());
        let options = databases::Options { reviewed: true, isoforms: false, trembl: false, irt: true, contaminants: true };
        for dark in [false, true] {
            for (save, sorted, name) in [(false, false, "choose"), (true, false, "save"), (false, true, "sorted")] {
                let catalog = catalog.clone();
                let mut app: Option<SageGui> = None;
                let mut harness = Harness::builder()
                    .with_size(egui::vec2(1100.0, 860.0))
                    .with_pixels_per_point(1.25)
                    .build(move |ctx| {
                        let Some(app) = app.as_mut() else {
                            theme::install(ctx, dark);
                            let mut new = SageGui::new(ctx);
                            new.dark = dark;
                            theme::set_dark(ctx, dark);
                            new.tab = Tab::Files;
                            new.fit_step = FIT_STEPS;
                            let upid = catalog.proteomes.first().map(|p| p.upid.clone()).unwrap_or_default();
                            new.fasta_download.open_with(databases::Target::Fasta, "D:\\XNova-v2.8.2-windows-x64\\Databases", catalog.clone());
                            new.fasta_download.preview(&upid, options, save, sorted);
                            app = Some(new);
                            return;
                        };
                        app.draw(ctx);
                    });
                harness.run_steps(6);
                let theme = if dark { "dark" } else { "light" };
                let path = out.join(format!("fasta_download_{name}_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }
    }

    /// The new-version choice at a version's first start, and the notice of a
    /// newer version opened from the toolbar, in the light and dark themes:
    /// `SAGE_GUI_FIGURES=<folder> cargo test -p sage-gui new_version_previews -- --ignored`
    #[test]
    #[ignore]
    fn new_version_previews() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let dir = std::env::temp_dir().join("xnova_update_preview");
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs();
        for dark in [false, true] {
            for (name, first_start) in [("dialog", true), ("notice", false)] {
                let _ = std::fs::remove_dir_all(&dir);
                std::fs::create_dir_all(&dir).unwrap();
                let file = dir.join("update-check.json");
                if !first_start {
                    // a yes, and an answer an hour ago (so nothing is asked) that named a newer release
                    let saved = update::Saved {
                        check: Some(true),
                        last_attempt: Some(now - 3600),
                        latest: Some(update::Release {
                            tag: "v2.6.0".into(),
                            summary: update::summary(
                                "XNova 2.6.0 checks for new versions when sage-gui starts, at most once a day, \
                                 if you agree. The search is unchanged: sage.exe gives the same results as 2.5.0.",
                            ),
                        }),
                        ..Default::default()
                    };
                    std::fs::write(&file, serde_json::to_string(&saved).unwrap()).unwrap();
                }
                let mut app: Option<SageGui> = None;
                let mut harness = Harness::builder()
                    .with_size(egui::vec2(1040.0, 780.0))
                    .with_pixels_per_point(1.5)
                    .build(move |ctx| {
                        let Some(app) = app.as_mut() else {
                            theme::install(ctx, dark);
                            let mut new = SageGui::new(ctx);
                            new.s = Settings::default();
                            new.dark = dark;
                            theme::set_dark(ctx, dark);
                            new.fit_step = FIT_STEPS;
                            // a closed port: nothing could be asked anyway
                            new.updates = update::Updates::at(Some(file.clone()), "http://127.0.0.1:9/", update::OWN);
                            new.updates.notice_open = !first_start;
                            app = Some(new);
                            return;
                        };
                        app.draw(ctx);
                    });
                harness.run_steps(6);
                let theme = if dark { "dark" } else { "light" };
                let path = out.join(format!("new_version_{name}_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }

        // the choice on the Files tab, under Programs (the yes kept above)
        let file = dir.join("update-check.json");
        let mut app: Option<SageGui> = None;
        let mut harness = Harness::builder().with_size(egui::vec2(980.0, 1500.0)).build_ui(move |ui| {
            let Some(app) = app.as_mut() else {
                theme::install(ui.ctx(), false);
                let mut new = SageGui::new(ui.ctx());
                new.s = Settings::default();
                new.dark = false;
                theme::set_dark(ui.ctx(), false);
                new.updates = update::Updates::at(Some(file.clone()), "http://127.0.0.1:9/", update::OWN);
                app = Some(new);
                return;
            };
            egui::ScrollArea::vertical().show(ui, |ui| app.files_tab(ui));
        });
        harness.run_steps(4);
        let path = out.join("new_version_files_tab.png");
        harness.render().expect("render").save(&path).unwrap();
        println!("{}", path.display());
    }

    /// Every tab, light and dark, with a real crosslink results folder
    /// (`SAGE_GUI_RESULTS`): its log (`<folder>.log`, if there is one) fills
    /// the Progress tab and its best crosslink the Annotated spectra:
    /// `SAGE_GUI_FIGURES=<out> cargo test -p sage-gui tab_previews -- --ignored`
    #[test]
    #[ignore]
    fn tab_previews() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        let results = std::env::var("SAGE_GUI_RESULTS").expect("set SAGE_GUI_RESULTS");
        std::fs::create_dir_all(&out).unwrap();
        let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests");
        let mut s = Settings::default();
        s.fasta = tests.join("Q99536.fasta").to_string_lossy().into_owned();
        s.spectra = vec![tests.join("LQSRPAAPPAPGPGQLTLR.mzML").to_string_lossy().into_owned()];
        s.output_directory = results.clone();
        s.crosslink.enabled = true;
        s.crosslink.multivalent = true;
        s.crosslink.valency = 3;
        // the search's log, as the runner writes it
        let mut log = vec!["--- Sage search ---".to_string()];
        let text = std::fs::read_to_string(format!("{}.log", results.trim_end_matches(['/', '\\']))).unwrap_or_default();
        log.extend(text.lines().filter(|l| l.starts_with('[')).map(str::to_string));
        log.push("=== Search finished ===".into());
        let tabs = [
            (Tab::Files, "files"),
            (Tab::Database, "database"),
            (Tab::Modifications, "modifications"),
            (Tab::Spectra, "spectra"),
            (Tab::Scoring, "scoring"),
            (Tab::Crosslink, "crosslinking"),
            (Tab::Quant, "quantification"),
            (Tab::Progress, "progress"),
            (Tab::Viewer, "annotated"),
        ];
        for dark in [false, true] {
            for (tab, name) in tabs {
                let settings = s.clone();
                let (folder, log) = (results.clone(), log.clone());
                let mut app: Option<SageGui> = None;
                let mut harness = Harness::builder()
                    .with_size(egui::vec2(1100.0, 800.0))
                    .with_pixels_per_point(1.5)
                    .build_state(
                        move |ctx, done: &mut bool| {
                            let Some(app) = app.as_mut() else {
                                theme::install(ctx, dark);
                                let mut new = SageGui::new(ctx);
                                new.s = settings.clone();
                                new.dark = dark;
                                theme::set_dark(ctx, dark);
                                new.tab = tab;
                                new.fit_step = FIT_STEPS;
                                let mut t = progress::Tracker::new(progress::Plan {
                                    files: 1,
                                    raw_files: 0,
                                    crosslink: true,
                                    linear: true,
                                    linear_proteins: false,
                                    linear_spectra: false,
                                    quant: false,
                                    gpu_backend: false,
                                    output_dir: PathBuf::from(&folder),
                                });
                                t.update(&log, log.len());
                                t.finish(progress::State::Finished, None, &log);
                                new.tracker = Some(t);
                                if tab == Tab::Viewer {
                                    new.viewer.open_and_pick(&folder);
                                }
                                app = Some(new);
                                return;
                            };
                            app.draw(ctx);
                            *done = tab != Tab::Viewer || app.viewer.pick_annotated();
                        },
                        false,
                    );
                let t = std::time::Instant::now();
                harness.run_steps(4);
                while !*harness.state() && t.elapsed().as_secs() < 90 {
                    harness.step();
                    std::thread::sleep(std::time::Duration::from_millis(5));
                }
                harness.run_steps(4);
                let theme = if dark { "dark" } else { "light" };
                let path = out.join(format!("tab_{name}_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }
    }

    /// A real search run by sage-gui's job runner, the way Run search runs it,
    /// with the Progress tab drawn while it runs: the log page early on, half
    /// way and at the end (`log_<n>_<theme>.png` in `SAGE_GUI_FIGURES`), and
    /// the log saved next to the results. `SAGE_GUI_SAGE` = sage.exe,
    /// `SAGE_GUI_CONFIG` = its configuration, `SAGE_GUI_DARK=1` for the dark theme:
    /// `cargo test -p sage-gui log_end_to_end -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn log_end_to_end() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        let sage = std::env::var("SAGE_GUI_SAGE").expect("set SAGE_GUI_SAGE");
        let config = std::env::var("SAGE_GUI_CONFIG").expect("set SAGE_GUI_CONFIG");
        let dark = std::env::var("SAGE_GUI_DARK").is_ok_and(|v| v == "1");
        std::fs::create_dir_all(&out).unwrap();
        let json: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&config).unwrap()).unwrap();
        let results = PathBuf::from(json["output_directory"].as_str().unwrap());
        let files = json["mzml_paths"].as_array().map_or(0, |a| a.len());
        let crosslink = json.get("crosslink").is_some_and(|c| !c.is_null());
        let narrowed = json["crosslink"]["linear_proteins"].as_bool() == Some(true);
        let skipped = json["crosslink"]["skip_linear_spectra"].as_bool() == Some(true);
        let saved_in = results.clone();
        let mut app: Option<SageGui> = None;
        // SAGE_GUI_WIDTH: another window width (logical points), to check the bars on a narrow window
        let width: f32 = std::env::var("SAGE_GUI_WIDTH").ok().and_then(|w| w.parse().ok()).unwrap_or(1400.0);
        let mut harness = Harness::builder()
            .with_size(egui::vec2(width, 1000.0))
            .with_pixels_per_point(1.25)
            .build_state(
                move |ctx, finished: &mut bool| {
                    let Some(app) = app.as_mut() else {
                        theme::install(ctx, dark);
                        let mut new = SageGui::new(ctx);
                        new.dark = dark;
                        theme::set_dark(ctx, dark);
                        new.fit_step = FIT_STEPS;
                        new.tab = Tab::Progress;
                        new.tracker = Some(progress::Tracker::new(progress::Plan {
                            files,
                            raw_files: 0,
                            crosslink,
                            linear: crosslink,
                            linear_proteins: narrowed,
                            linear_spectra: skipped,
                            quant: false,
                            gpu_backend: false,
                            output_dir: results.clone(),
                        }));
                        let step = Step {
                            title: "Sage search".into(),
                            program: PathBuf::from(&sage),
                            args: vec![config.clone().into(), "--threads".into(), "16".into()],
                            skip_if_exists: None,
                            memory_limit: None,
                            env: Vec::new(),
                        };
                        new.watch = Watch::default();
                        new.job = Some(Job::start(vec![step], ctx.clone()));
                        app = Some(new);
                        return;
                    };
                    app.draw(ctx);
                    *finished = app.watch.saved;
                },
                false,
            );
        let theme = if dark { "dark" } else { "light" };
        let started = std::time::Instant::now();
        let mut shots = vec![25u64, 150];
        while !*harness.state() && started.elapsed().as_secs() < 3600 {
            harness.step();
            std::thread::sleep(std::time::Duration::from_millis(100));
            if shots.first().is_some_and(|&s| started.elapsed().as_secs() >= s) {
                let s = shots.remove(0);
                let path = out.join(format!("log_{s}s_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }
        harness.run_steps(4);
        let path = out.join(format!("log_end_{theme}.png"));
        harness.render().expect("render").save(&path).unwrap();
        println!("{} after {:.0} s", path.display(), started.elapsed().as_secs_f64());
        let saved: Vec<_> = std::fs::read_dir(&saved_in)
            .unwrap()
            .filter_map(Result::ok)
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with("xnova_log_"))
            .collect();
        println!("saved: {saved:?}");
        assert!(!saved.is_empty(), "the log is saved next to the results");
    }

    /// The list of every FASTA protein starts hidden; the chosen ones are
    /// always shown, and the list opens on a click
    #[test]
    fn labelled_protein_list_starts_hidden() {
        use egui_kittest::kittest::Queryable;
        let fasta = std::env::temp_dir().join(format!("sage_gui_labelled_{}.fasta", std::process::id()));
        std::fs::write(
            &fasta,
            ">sp|P08518|RPB2_YEAST RNA polymerase II subunit RPB2 OS=Yeast\nMSDLANSEK\n\
             >sp|P16370|RPB3_YEAST RNA polymerase II subunit RPB3 OS=Yeast\nMSEEGPQVK\n\
             >sp|P34087|RPB7_YEAST RNA polymerase II subunit RPB7 OS=Yeast\nMFFIKDLSK\n",
        )
        .unwrap();
        let mut s = Settings::default();
        s.fasta = fasta.to_string_lossy().into_owned();
        // named by a part of the accession, as a configuration file may
        s.labelled_proteins.insert("P08518".into(), sage_core::labelled::Isotope::N15);
        // fonts take effect on the frame after they are set
        let mut installed = false;
        let mut harness = Harness::builder()
            .with_size(egui::vec2(900.0, 700.0))
            .build_ui(move |ui| {
                if !installed {
                    theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                labelled_proteins(ui, &mut s)
            });
        harness.run();
        assert!(harness.query_by_label("P08518").is_some(), "the chosen protein is shown");
        assert!(harness.query_by_label("RNA polymerase II subunit RPB2").is_some(), "with its name");
        assert!(harness.query_by_label("sp|P16370|RPB3_YEAST").is_none(), "the full list starts hidden");
        harness.get_by_label("Choose proteins (3 in the FASTA)").click();
        harness.run();
        assert!(harness.query_by_label("sp|P16370|RPB3_YEAST").is_some(), "the list opens");
        assert!(harness.query_by_label("sp|P34087|RPB7_YEAST").is_some());
        let _ = std::fs::remove_file(&fasta);
    }

    /// A harness drawing one tab with its own settings and an in-memory library
    fn library_harness(
        state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>>,
        crosslinking: bool,
    ) -> Harness<'static> {
        let mut installed = false;
        let mut lookup = unimod::Lookup::default();
        Harness::builder().with_size(egui::vec2(1300.0, 2000.0)).build_ui(move |ui| {
            // fonts take effect on the frame after they are set
            if !installed {
                theme::install(ui.ctx(), false);
                installed = true;
                return;
            }
            let (s, lib, ed) = &mut *state.borrow_mut();
            if crosslinking {
                crosslink_tab(ui, s, lib, ed)
            } else {
                modifications_tab(ui, s, &mut lookup, lib, ed)
            }
        })
    }

    /// Pictures of the saved crosslinkers and modifications panels, with a
    /// few entries and one being edited (`SAGE_GUI_FIGURES` = output folder)
    #[test]
    #[ignore]
    fn library_panels_preview() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>> = Default::default();
        {
            let (s, lib, ed) = &mut *state.borrow_mut();
            s.crosslink.enabled = true;
            for (name, reagent) in [("DSSO-d8", Reagent::Dsso), ("cliXlink", Reagent::Clixlink), ("EDC, K to DE", Reagent::Edc)] {
                let mut xl = settings::Crosslink { enabled: true, reagent, ..Default::default() };
                if let Some((a, b)) = reagent.sites() {
                    xl.two_sites = true;
                    xl.site1 = a;
                    xl.site2 = b;
                }
                xl.reset_stubs();
                lib.put_linker(library::SavedLinker::from_crosslink(name, &xl), None).unwrap();
            }
            lib.crosslinkers[0].apply(&mut s.crosslink);
            for (name, i) in [("Carbamidomethyl (C)", 0), ("Oxidation (M)", 2), ("Phospho (S)", 4)] {
                lib.put_mod(library::SavedMod::from_modification(name, &(&settings::PRESETS[i]).into()), None).unwrap();
            }
            ed.mod_edit = Some((2, lib.modifications[2].clone()));
            ed.mod_save = Some((1, "Oxidation (M)".into()));
        }
        for (name, crosslinking) in [("library_crosslinking", true), ("library_modifications", false)] {
            let mut harness = library_harness(state.clone(), crosslinking);
            harness.run();
            let image = harness.render().expect("render");
            let path = out.join(format!("{name}.png"));
            image.save(&path).unwrap();
            println!("{}", path.display());
        }
        // a saved crosslinker being edited
        {
            let (s, _, ed) = &mut *state.borrow_mut();
            ed.linker_edit = Some(library::LinkerEdit { index: 0, name: "DSSO-d8".into(), before: s.crosslink.clone() });
        }
        let mut harness = library_harness(state.clone(), true);
        harness.run();
        let path = out.join("library_crosslinking_edit.png");
        harness.render().expect("render").save(&path).unwrap();
        println!("{}", path.display());
    }

    /// The Progress tab's step marks (done, under way, to come; failed) and
    /// XNova's usage meters along the bottom, mid-search and after a failure,
    /// light and dark: `progress_marks_<running|failed>_<light|dark>.png` in
    /// `SAGE_GUI_FIGURES`
    #[test]
    #[ignore]
    fn progress_marks_preview() {
        use std::time::{Duration, Instant};
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        for dark in [false, true] {
            for (name, failed) in [("running", false), ("failed", true)] {
                let mut app: Option<SageGui> = None;
                let mut harness = Harness::builder()
                    .with_size(egui::vec2(1100.0, 620.0))
                    .with_pixels_per_point(1.5)
                    .build_state(
                        move |ctx, _: &mut ()| {
                            let Some(app) = app.as_mut() else {
                                theme::install(ctx, dark);
                                let mut new = SageGui::new(ctx);
                                new.dark = dark;
                                theme::set_dark(ctx, dark);
                                new.tab = Tab::Progress;
                                let mut t = progress::Tracker::new(progress::Plan {
                                    files: 4,
                                    raw_files: 4,
                                    crosslink: true,
                                    linear: true,
                                    linear_proteins: true,
                                    linear_spectra: false,
                                    quant: false,
                                    gpu_backend: true,
                                    output_dir: PathBuf::from("C:/results"),
                                });
                                t.converted = 4;
                                t.files_done = 2;
                                t.linear_files_done = Some(4);
                                t.current = 5;
                                for i in 0..5 {
                                    t.took[i] = Some(Duration::from_secs(4 + 37 * i as u64));
                                }
                                if failed {
                                    t.finish(progress::State::Failed, Some("sage.exe exited with exit code: 1"), &[]);
                                }
                                new.tracker = Some(t);
                                app = Some(new);
                                return;
                            };
                            app.draw(ctx);
                        },
                        (),
                    );
                harness.run_steps(4);
                // the usage meters fill in after the first sample, about a second
                let start = Instant::now();
                while start.elapsed() < Duration::from_millis(2500) {
                    harness.step();
                    std::thread::sleep(Duration::from_millis(50));
                }
                harness.run_steps(2);
                let theme = if dark { "dark" } else { "light" };
                let path = out.join(format!("progress_marks_{name}_{theme}.png"));
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        }
    }

    /// Files > Resources with three graphics cards listed: each on its own line,
    /// clear of the GPU support row (`resources_gpus.png` in `SAGE_GUI_FIGURES`)
    #[test]
    #[ignore]
    fn resources_gpus_preview() {
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let mut app: Option<SageGui> = None;
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1100.0, 560.0)).build_ui(move |ui| {
            if !installed {
                theme::install(ui.ctx(), true);
                theme::set_dark(ui.ctx(), true);
                installed = true;
                return;
            }
            let app = app.get_or_insert_with(|| {
                let mut a = SageGui::new(ui.ctx());
                a.probed_sage = a.sage_exe.clone();
                a.gpu_probe = None;
                let gpu = |name: &str, gb: u64, luid: &str| system::Gpu { name: name.into(), vram: gb << 30, shared: 0, luid: luid.into() };
                a.gpus = vec![
                    gpu("NVIDIA T400 4GB", 4, "luid_a"),
                    gpu("NVIDIA RTX 5000 Ada Generation", 32, "luid_b"),
                    gpu("NVIDIA RTX 5000 Ada Generation", 32, "luid_c"),
                ];
                a.gpu_support = Some(system::GpuSupport::Yes(vec![
                    "NVIDIA T400 4GB | Dx12 | DiscreteGpu".into(),
                    "NVIDIA RTX 5000 Ada Generation | Dx12 | DiscreteGpu".into(),
                    "NVIDIA RTX 5000 Ada Generation | Dx12 | DiscreteGpu".into(),
                ]));
                a
            });
            egui::ScrollArea::vertical().show(ui, |ui| app.resources(ui));
        });
        harness.run_steps(6);
        let path = out.join("resources_gpus.png");
        harness.render().expect("render").save(&path).unwrap();
        println!("{}", path.display());
    }

    /// Numbers typed into Files > Resources' CPU threads and Max RAM fields
    /// (the fields that closed XNova in a Remote Desktop session) are taken,
    /// and held to what the computer has. Typed as an input method commits
    /// text, as Remote Desktop keyboards often do.
    #[test]
    fn resource_numbers_can_be_typed() {
        use egui_kittest::kittest::{Key, Queryable};
        let cpus = system::cpu_threads();
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1100.0, 700.0)).build_state(
            move |ctx, app: &mut Option<SageGui>| {
                // fonts take effect on the frame after they are set
                if !installed {
                    theme::install(ctx, false);
                    installed = true;
                    return;
                }
                let app = app.get_or_insert_with(|| {
                    let mut a = SageGui::new(ctx);
                    a.probed_sage = a.sage_exe.clone();
                    a.gpu_probe = None;
                    a.gpu_support = Some(system::GpuSupport::No);
                    a.threads = 1;
                    a.max_ram_gb = 0.0;
                    a
                });
                egui::CentralPanel::default().show(ctx, |ui| app.resources(ui));
            },
            None,
        );
        harness.run_steps(3);
        let mut typed = |harness: &mut Harness<'_, Option<SageGui>>, field: usize, text: &str| {
            {
                let fields = harness.get_all_by_role(egui::accesskit::Role::SpinButton).collect::<Vec<_>>();
                fields[field].focus();
            }
            harness.run_steps(2);
            {
                let fields = harness.get_all_by_role(egui::accesskit::Role::SpinButton).collect::<Vec<_>>();
                let node = fields.get(field).copied();
                // editing: the field is a text box now
                let text_box = harness.query_all_by_role(egui::accesskit::Role::TextInput).next();
                let target = text_box.or(node).expect("the field");
                // clear what is there (kittest sends no modifiers, so no Ctrl+A)
                target.press_keys(&[Key::Backspace; 8]);
                target.type_text(text);
                target.key_press(Key::Enter);
            }
            harness.run_steps(3);
        };
        typed(&mut harness, 0, "8");
        let threads = harness.state().as_ref().unwrap().threads;
        assert_eq!(threads, 8.min(cpus), "CPU threads typed");
        typed(&mut harness, 0, "100000");
        assert_eq!(harness.state().as_ref().unwrap().threads, cpus, "held to the computer's {cpus}");
        typed(&mut harness, 1, "48");
        assert_eq!(harness.state().as_ref().unwrap().max_ram_gb, 48.0, "Max RAM typed");
        typed(&mut harness, 1, "-5");
        assert_eq!(harness.state().as_ref().unwrap().max_ram_gb, 0.0, "no negative RAM");
    }

    /// Files > Resources on a computer with two GPUs (an NVIDIA T400 and an RTX
    /// 5000 Ada), the GPU menu open (`gpu_menu.png` in `SAGE_GUI_FIGURES`)
    #[test]
    #[ignore]
    fn gpu_menu_preview() {
        use egui_kittest::kittest::Queryable;
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let mut app: Option<SageGui> = None;
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1300.0, 900.0)).build_ui(move |ui| {
            // fonts take effect on the frame after they are set
            if !installed {
                theme::install(ui.ctx(), false);
                installed = true;
                return;
            }
            let app = app.get_or_insert_with(|| {
                let mut a = SageGui::new(ui.ctx());
                a.probed_sage = a.sage_exe.clone();
                a.gpu_probe = None;
                a.gpu_device = String::new();
                a.gpu_support = Some(system::GpuSupport::Yes(vec![
                    "NVIDIA T400 | Dx12 | DiscreteGpu".into(),
                    "NVIDIA RTX 5000 Ada Generation | Dx12 | DiscreteGpu".into(),
                    "Microsoft Basic Render Driver | Dx12 | Cpu".into(),
                ]));
                a
            });
            app.resources(ui);
        });
        harness.run();
        harness.get_all_by_role(egui::accesskit::Role::ComboBox).last().expect("the GPU menu").click();
        harness.run();
        harness.run_steps(10);
        let path = out.join("gpu_menu.png");
        harness.render().expect("render").save(&path).unwrap();
        println!("{}", path.display());
    }

    /// The crosslinker's diagnostic ions: a preset brings its own (DSS: six,
    /// IM-NH3 with a bonus), Add an ion and Reset change them, the scoring
    /// box switches the bonus off, and TG2 brings its K-Q ions and two ends.
    /// With `SAGE_GUI_FIGURES` set, the tab is saved as a picture
    /// (`diagnostic_ions.png`)
    #[test]
    fn diagnostic_ions_section() {
        use egui_kittest::kittest::Queryable;
        let state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>> = Default::default();
        state.borrow_mut().0.crosslink.enabled = true;
        let mut harness = library_harness(state.clone(), true);
        harness.run();
        {
            let xl = &state.borrow().0.crosslink;
            assert_eq!(xl.diagnostic_ions.len(), 6);
            assert!(xl.diagnostic_scoring);
            assert!(xl.diagnostic_ions.iter().any(|i| i.name == "IM-NH3" && i.bonus == 4.0));
        }
        if let Some(dir) = std::env::var_os("SAGE_GUI_FIGURES").map(std::path::PathBuf::from) {
            // let the grid settle on its column widths
            harness.run_steps(30);
            std::fs::create_dir_all(&dir).unwrap();
            let path = dir.join("diagnostic_ions.png");
            harness.render().expect("render").save(&path).unwrap();
            println!("{}", path.display());
            // and a field's explanation, shown on hover
            harness.get_by_label("Bonus").hover();
            harness.run_steps(60);
            let path = dir.join("diagnostic_ions_tooltip.png");
            harness.render().expect("render").save(&path).unwrap();
            println!("{}", path.display());
        }
        harness.get_by_label("Add an ion").click();
        harness.run();
        assert_eq!(state.borrow().0.crosslink.diagnostic_ions.len(), 7);
        harness.get_by_label("Reset to DSS values").click();
        harness.run();
        assert_eq!(state.borrow().0.crosslink.diagnostic_ions, Reagent::Dss.linker_ions());
        harness.get_by_label("add the bonus of the ions found to the FDR score").click();
        harness.run();
        assert!(!state.borrow().0.crosslink.diagnostic_scoring);

        // TG2 from the Reagent menu (the tab's first): a lysine to a glutamine, and its ions
        harness.get_all_by_role(egui::accesskit::Role::ComboBox).next().expect("the Reagent menu").click();
        harness.run();
        harness.get_by_label(Reagent::Tg2.label()).click();
        harness.run();
        let xl = &state.borrow().0.crosslink;
        assert_eq!(xl.reagent, Reagent::Tg2);
        assert!(xl.two_sites);
        assert_eq!((xl.site1.to_spec(), xl.site2.to_spec()), ("K".to_string(), "Q".to_string()));
        let names: Vec<&str> = xl.diagnostic_ions.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(names, ["KQ", "KQ-NH3", "P", "P-NH3"]);
        assert!((xl.linker_mass() + 17.026549).abs() < 1e-6);
    }

    /// The disulfide preset from the Reagent menu: cysteines at both ends, its
    /// guidance, its two options and the ETD search's warning; an NHS ester
    /// chosen after it brings the amines back
    #[test]
    fn disulfide_preset() {
        use egui_kittest::kittest::Queryable;
        let state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>> = Default::default();
        state.borrow_mut().0.crosslink.enabled = true;
        let mut harness = library_harness(state.clone(), true);
        harness.run();
        // the menu may still be open from the last pick: a click on it would close it
        let pick = |harness: &mut Harness<'static>, reagent: Reagent| {
            if harness.query_by_label(reagent.label()).is_none() {
                harness.get_all_by_role(egui::accesskit::Role::ComboBox).next().expect("the Reagent menu").click();
                harness.run();
            }
            harness.get_by_label(reagent.label()).click();
            harness.run();
        };
        pick(&mut harness, Reagent::Disulfide);
        {
            let xl = &state.borrow().0.crosslink;
            assert_eq!(xl.reagent, Reagent::Disulfide);
            assert!(!xl.two_sites);
            assert_eq!((xl.residues.as_str(), xl.protein_nterm), ("C", false));
            assert!(!xl.cleaved_disulfide_ions && !xl.disulfide_etd);
            let names: Vec<&str> = xl.diagnostic_ions.iter().map(|i| i.name.as_str()).collect();
            assert_eq!(names, ["P", "P-2H", "P+S", "P-H2S", "P-H"]);
        }
        assert!(harness.query_by_label_contains("block the free cysteines").is_some());
        assert!(harness.query_by_label_contains("always, for a disulfide").is_some());
        // the ETD search, and the warning that it is for ETD or EThcD spectra only
        let warning = "ETD / EThcD disulfide search on: for ETD or EThcD spectra only";
        assert!(harness.query_by_label_contains(warning).is_none());
        harness.get_by_label("find each pair from the two peptides ETD releases").click();
        harness.run();
        assert!(state.borrow().0.crosslink.disulfide_etd);
        assert!(harness.query_by_label_contains(warning).is_some());
        assert!(harness.query_by_label_contains("The ETD / EThcD disulfide search always runs on the CPU").is_some());
        harness.get_by_label("also match the ions of a broken S-S bond (pb, py)").click();
        harness.run();
        assert!(state.borrow().0.crosslink.cleaved_disulfide_ions);
        // heavy fragments' isotope peaks: matched for disulfides unless unticked
        assert!(state.borrow().0.crosslink.fragment_isotopes_on());
        harness.get_by_label("also match their isotope peaks").click();
        harness.run();
        assert_eq!(state.borrow().0.crosslink.fragment_isotopes, Some(false));
        if let Some(dir) = std::env::var_os("SAGE_GUI_FIGURES").map(std::path::PathBuf::from) {
            harness.run_steps(30);
            std::fs::create_dir_all(&dir).unwrap();
            let path = dir.join("disulfide.png");
            harness.render().expect("render").save(&path).unwrap();
            println!("{}", path.display());
        }
        // back to DSS: lysines and protein N-termini again
        pick(&mut harness, Reagent::Dss);
        let xl = &state.borrow().0.crosslink;
        assert_eq!((xl.residues.as_str(), xl.protein_nterm), ("K", true));
        assert!(harness.query_by_label_contains(warning).is_none());
    }

    /// The crosslinker menus: SDA brings its two ends, and a monolink is added
    /// as a variable modification on K. With `SAGE_GUI_FIGURES` set, the open
    /// menus are saved as pictures (`menu_reagents.png`, `menu_monolinks.png`)
    #[test]
    fn crosslinker_menus() {
        use egui_kittest::kittest::Queryable;
        let out = std::env::var_os("SAGE_GUI_FIGURES").map(std::path::PathBuf::from);
        let save = |harness: &mut Harness<'static>, name: &str| {
            if let Some(dir) = &out {
                // let the menu grow to its full height
                harness.run_steps(30);
                std::fs::create_dir_all(dir).unwrap();
                let path = dir.join(name);
                harness.render().expect("render").save(&path).unwrap();
                println!("{}", path.display());
            }
        };
        let state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>> = Default::default();
        state.borrow_mut().0.crosslink.enabled = true;

        let mut harness = library_harness(state.clone(), true);
        harness.run();
        // egui's menu buttons have no text for accessibility: the Reagent
        // menu is the tab's first
        let first_menu = |harness: &Harness<'static>| {
            harness.get_all_by_role(egui::accesskit::Role::ComboBox).next().expect("a menu").click()
        };
        first_menu(&harness);
        harness.run();
        save(&mut harness, "menu_reagents.png");
        harness.get_by_label(Reagent::Sda.label()).click();
        harness.run();
        {
            let xl = &state.borrow().0.crosslink;
            assert_eq!(xl.reagent, Reagent::Sda);
            assert!(xl.two_sites, "SDA's ends react with different groups");
            assert_eq!(xl.site1.to_spec(), "KSTY[");
            assert_eq!(xl.site2.to_spec(), sage_core::crosslink::SDA_CARBENE);
        }

        let mut harness = library_harness(state.clone(), false);
        harness.run();
        // the Add crosslinker monolink menu is the tab's second
        harness.get_all_by_role(egui::accesskit::Role::ComboBox).nth(1).expect("the monolink menu").click();
        harness.run();
        save(&mut harness, "menu_monolinks.png");
        // DSS/BS3, DSG/BS2G, DSSO: the third row's Tris
        harness.get_all_by_label("+Tris").nth(2).expect("DSSO's row").click();
        harness.run();
        let (s, _, _) = &*state.borrow();
        let m = s.mods.last().unwrap();
        assert_eq!((m.target.as_str(), m.mass, m.name.as_str(), m.kind), ("K", 279.077658, "UNIMOD:1880", ModKind::Variable));
    }

    /// Saved crosslinkers: save the one set up, use it, edit it (cancel, then
    /// save the changes) and delete it
    #[test]
    fn saved_crosslinkers_save_use_edit_delete() {
        use egui_kittest::kittest::Queryable;
        let state: std::rc::Rc<std::cell::RefCell<(Settings, library::Library, library::Editor)>> = Default::default();
        {
            let (s, _, ed) = &mut *state.borrow_mut();
            s.crosslink.enabled = true;
            s.crosslink.reagent = Reagent::Dsso;
            s.crosslink.reset_stubs();
            ed.linker_name = "DSSO-d8".into();
        }
        let mut harness = library_harness(state.clone(), true);
        harness.run();
        harness.get_by_label("Save").click();
        harness.run();
        {
            let (_, lib, _) = &*state.borrow();
            assert_eq!(lib.crosslinkers.len(), 1);
            let l = &lib.crosslinkers[0];
            assert_eq!(l.name, "DSSO-d8");
            assert!(l.cleavable && (l.mass - 158.00376).abs() < 1e-9 && (l.stub_long - 103.9932).abs() < 1e-9);
        }
        assert!(harness.query_by_label_contains("Saved \"DSSO-d8\"").is_some());

        // Use: from another reagent back to the saved one, shown by name in the Reagent menu
        state.borrow_mut().0.crosslink.reagent = Reagent::Dss;
        harness.run();
        harness.get_by_label("Use").click();
        harness.run();
        {
            let xl = &state.borrow().0.crosslink;
            assert_eq!(xl.reagent, Reagent::Custom);
            assert!(xl.is_cleavable() && (xl.linker_mass() - 158.00376).abs() < 1e-9);
        }
        {
            // (a menu's text is drawn, not exposed as a label)
            let (s, lib, _) = &*state.borrow();
            assert_eq!(library::reagent_text(&s.crosslink, lib), "DSSO-d8 (saved)", "the Reagent menu names it");
        }

        // Edit, change the mass, Cancel: the saved one and the set-up are as before
        harness.get_by_label("Edit").click();
        harness.run();
        assert!(harness.query_by_label_contains("Editing the saved crosslinker").is_some());
        state.borrow_mut().0.crosslink.custom_mass = 1.0;
        harness.run();
        harness.get_by_label("Cancel").click();
        harness.run();
        {
            let (s, lib, ed) = &*state.borrow();
            assert!(ed.linker_edit.is_none());
            assert!((lib.crosslinkers[0].mass - 158.00376).abs() < 1e-9);
            assert!((s.crosslink.linker_mass() - 158.00376).abs() < 1e-9, "the crosslinker from before Edit");
        }

        // Edit, rename, change the mass and reactive residues, Save changes
        harness.get_by_label("Edit").click();
        harness.run();
        {
            let (s, _, ed) = &mut *state.borrow_mut();
            s.crosslink.custom_mass = 166.05;
            s.crosslink.residues = "KSTY".into();
            ed.linker_edit.as_mut().unwrap().name = "DSSO heavy".into();
        }
        harness.run();
        harness.get_by_label("Save changes").click();
        harness.run();
        {
            let (_, lib, ed) = &*state.borrow();
            assert!(ed.linker_edit.is_none());
            assert_eq!(lib.crosslinkers.len(), 1);
            let l = &lib.crosslinkers[0];
            assert_eq!((l.name.as_str(), l.residues.as_str()), ("DSSO heavy", "KSTY"));
            assert!((l.mass - 166.05).abs() < 1e-9 && l.cleavable);
        }

        // Delete asks first; Keep keeps it, Delete removes it
        harness.get_by_label("Delete").click();
        harness.run();
        assert!(harness.query_by_label("Delete \"DSSO heavy\"?").is_some());
        harness.get_by_label("Keep").click();
        harness.run();
        assert_eq!(state.borrow().1.crosslinkers.len(), 1);
        harness.get_by_label("Delete").click();
        harness.run();
        harness.get_by_label("Delete").click();
        harness.run();
        assert!(state.borrow().1.crosslinkers.is_empty());
        assert!(harness.query_by_label_contains("Deleted \"DSSO heavy\"").is_some());
    }

    /// Saved modifications: save a row of the table under a name, add it to a
    /// search, edit it and delete it
    #[test]
    fn saved_modifications_save_add_edit_delete() {
        use egui_kittest::kittest::Queryable;
        let state = std::rc::Rc::new(std::cell::RefCell::new(Default::default()));
        {
            let (s, _, _): &mut (Settings, library::Library, library::Editor) = &mut *state.borrow_mut();
            s.mods = vec![(&settings::PRESETS[0]).into(), (&settings::PRESETS[2]).into()];
        }
        let mut harness = library_harness(state.clone(), false);
        harness.run();
        assert!(harness.query_by_label("No saved modifications yet.").is_some());
        // Save… on the oxidation row: named after its Unimod record
        harness.get_all_by_label("Save…").nth(1).unwrap().click();
        harness.run();
        assert_eq!(state.borrow().2.mod_save.as_ref().unwrap().1, "Oxidation (M)");
        harness.get_by_label("Save").click();
        harness.run();
        {
            let (_, lib, ed) = &*state.borrow();
            assert!(ed.mod_save.is_none());
            assert_eq!(lib.modifications.len(), 1);
            let m = &lib.modifications[0];
            assert_eq!((m.name.as_str(), m.target.as_str(), m.proforma.as_str(), m.kind), ("Oxidation (M)", "M", "UNIMOD:35", ModKind::Variable));
        }
        // it is in the search already; removed from the search, Add puts it back
        assert!(harness.query_by_label("✔ added").is_some());
        state.borrow_mut().0.mods.remove(1);
        harness.run();
        harness.get_by_label("Add").click();
        harness.run();
        {
            let mods = &state.borrow().0.mods;
            assert_eq!(mods.len(), 2);
            assert_eq!((mods[1].target.as_str(), mods[1].name.as_str()), ("M", "UNIMOD:35"));
        }

        // Edit in place, then Save
        harness.get_by_label("Edit").click();
        harness.run();
        {
            let (_, _, ed) = &mut *state.borrow_mut();
            let draft = &mut ed.mod_edit.as_mut().unwrap().1;
            draft.name = "Dioxidation (M)".into();
            draft.mass = 31.989829;
            draft.proforma = "UNIMOD:425".into();
        }
        harness.run();
        harness.get_by_label("Save").click();
        harness.run();
        {
            let (_, lib, ed) = &*state.borrow();
            assert!(ed.mod_edit.is_none());
            let m = &lib.modifications[0];
            assert_eq!((m.name.as_str(), m.proforma.as_str()), ("Dioxidation (M)", "UNIMOD:425"));
            assert!((m.mass - 31.989829).abs() < 1e-9);
        }

        // Delete, confirmed
        harness.get_by_label("Delete").click();
        harness.run();
        harness.get_by_label("Delete").click();
        harness.run();
        assert!(state.borrow().1.modifications.is_empty());
    }

    /// The Unimod lookup answers from the copy bundled with XNova: a record is
    /// found, and a missing one is reported (unimod.org is not contacted, as
    /// "Check unimod.org" is not clicked)
    #[test]
    fn unimod_lookup_needs_no_internet() {
        use egui_kittest::kittest::Queryable;
        let cases: [(&str, &[&str]); 2] = [
            ("UNIMOD:35", &["(Oxidation or Hydroxylation)"]),
            ("99999", &["is not in the copy of Unimod bundled with XNova", "Unimod has no record with accession #99999"]),
        ];
        for (input, expected) in cases {
            let mut s = Settings::default();
            let mut lk = unimod::Lookup { input: input.into(), ..Default::default() };
            let mut installed = false;
            let mut harness = Harness::builder()
                .with_size(egui::vec2(900.0, 600.0))
                .build_ui(move |ui| {
                    // fonts take effect on the frame after they are set
                    if !installed {
                        theme::install(ui.ctx(), false);
                        installed = true;
                        return;
                    }
                    unimod_panel(ui, &mut s, &mut lk)
                });
            harness.step();
            harness.step();
            assert!(harness.query_by_label_contains("Design Science License").is_some(), "Unimod's notice is shown");
            harness.get_by_label("Look up").click();
            let mut found = false;
            for _ in 0..500 {
                harness.step();
                if expected.iter().any(|e| harness.query_by_label_contains(e).is_some()) {
                    found = true;
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            assert!(found, "{input}: none of {expected:?} shown");
            assert!(harness.query_by_label_contains("Downloading").is_none(), "{input}: nothing downloaded");
        }
    }

    /// Thermo .raw files are read directly by default; converting them first
    /// is a choice under Files > Programs. TMT reporters, their S/N too, are
    /// read from .raw files directly: no warning either way
    #[test]
    fn thermo_raw_read_directly_or_converted() {
        use egui_kittest::kittest::Queryable;
        // (Settings::is_thermo_raw wants an existing file)
        let dir = std::env::temp_dir().join(format!("sage_gui_thermo_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let raw = dir.join("run1.raw");
        std::fs::write(&raw, b"").unwrap();
        let raw_path = raw.display().to_string();
        let state = std::rc::Rc::new(std::cell::RefCell::new(None::<SageGui>));
        let shared = state.clone();
        let mut harness = Harness::builder().with_size(egui::vec2(1100.0, 3000.0)).build_ui(move |ui| {
            let mut app = shared.borrow_mut();
            let Some(app) = app.as_mut() else {
                theme::install(ui.ctx(), false);
                let mut new = SageGui::new(ui.ctx());
                // (new() restores the saved choice: start from the default)
                new.convert_raw = false;
                new.s.spectra = vec![raw_path.clone()];
                new.s.tmt = Tmt::Tmt10;
                new.s.tmt_sn = true;
                *app = Some(new);
                return;
            };
            app.files_tab(ui);
        });
        harness.run_steps(4);
        assert!(harness.query_by_label("read directly (sage.exe)").is_some());
        assert!(harness.query_by_label("RAW converter").is_none(), "no converter needed to read .raw files");
        assert!(harness.query_by_label_contains("TMT signal-to-noise needs").is_none(), "S/N from .raw files read directly");
        // converting first: the converter is asked for
        harness.get_by_label("convert to mzML first").click();
        harness.run_steps(4);
        assert!(state.borrow().as_ref().unwrap().convert_raw);
        assert!(harness.query_by_label("RAW converter").is_some());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// "Open in xiVIEW" with the choice of crosslinks, for a folder with
    /// crosslinks; without the xiVIEW files it says so instead of opening
    #[test]
    fn open_in_xiview_controls() {
        use egui_kittest::kittest::Queryable;
        let folder = std::env::temp_dir().join(format!("sage_gui_xiview_{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        std::fs::write(folder.join("crosslinks.sage.tsv"), "psm_id\n").unwrap();
        let path = folder.clone();
        let mut app: Option<SageGui> = None;
        let mut harness = Harness::builder().with_size(egui::vec2(900.0, 200.0)).build_ui(move |ui| {
            let Some(app) = app.as_mut() else {
                theme::install(ui.ctx(), false);
                app = Some(SageGui::new(ui.ctx()));
                return;
            };
            app.xiview_controls(ui, &path);
        });
        harness.run();
        assert!(harness.query_by_label("Open in xiVIEW").is_some());
        // (the test binary has no xiview folder next to it: nothing is opened)
        if xiview::server::app_folder().is_none() {
            harness.get_by_label("Open in xiVIEW").click();
            harness.run();
            assert!(
                harness.query_by_label_contains("xiVIEW is not installed").is_some(),
                "a missing xiview folder is reported"
            );
        }
        let _ = std::fs::remove_dir_all(&folder);
    }
}
