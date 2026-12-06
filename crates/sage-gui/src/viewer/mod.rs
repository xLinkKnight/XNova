//! "Annotated spectra" tab: the matches of a results folder and, for the one
//! picked, its spectrum annotated by Annotator's engine (see [`model`]).

pub mod circos;
mod circos_view;
pub mod fdr;
pub mod figure;
pub mod highlight;
pub mod loader;
pub mod mobiligram;
pub mod model;
pub mod network;
mod network_view;
pub mod protein_info;
pub mod species;

use eframe::egui::{self, Color32, RichText, Ui};
use egui_plot::{Bar, BarChart, Plot, PlotPoint, Text, VLine};
use highlight::{Focus, Glyph, Highlight};
use model::{annotate, Annotation, Kind, Model, Peaks, Results, Series, SpectrumKey, StubIonKind};
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::sync::Arc;

pub struct Viewer {
    pub folder: String,
    results: Option<Arc<Results>>,
    message: Option<(bool, String)>,
    spectra: HashMap<SpectrumKey, Peaks>,
    /// The results folder being read (in the background)
    opening: Option<Receiver<Result<Results, String>>>,
    /// Reads spectra in the background: the match picked, then the rows in view
    loader: Option<loader::Loader>,
    /// Spectra asked for as rows in view, and as the match picked (each
    /// once); and those not in their file
    requested: HashSet<SpectrumKey>,
    picked: HashSet<SpectrumKey>,
    not_found: HashSet<SpectrumKey>,
    /// The spectrum file being read
    reading: Option<String>,
    /// timsTOF runs of the shown matches opened (in the background), of all
    runs: (usize, usize),
    /// Which kinds of match are listed: linear, crosslinks (pairs),
    /// loop-links, multivalent species
    show_linear: bool,
    show_pairs: bool,
    show_loops: bool,
    show_multi: bool,
    /// The kinds of match in the results (in [`Kind`] order)
    present: [bool; 4],
    targets_only: bool,
    max_q: f32,
    search: String,
    /// Indices into `results.matches` passing the filters, best first
    shown: Vec<usize>,
    filter_key: String,
    selected: Option<usize>,
    /// Row of the list (in `shown`) to scroll into view: the arrow keys moved there
    scroll_to: Option<usize>,
    /// The list's scroll offset and the part of it in view, last frame
    list_scroll: (f32, egui::Rect),
    model: Model,
    label_all: bool,
    export: ExportSettings,
    annotation: Option<Result<Annotation, String>>,
    /// Its peptides' proteins and link positions, for the peptide map
    labels: Vec<model::PeptideLabel>,
    annotated: Option<(usize, Model)>,
    /// The annotation's ions, with their glyphs in the map and residues
    ions: Vec<highlight::Ion>,
    /// The peak or map glyph under the pointer (last frame), and the one
    /// clicked: its ions are picked out in the spectrum and the map
    hovered_ion: Option<Focus>,
    pinned_ion: Option<Focus>,
    /// Where the spectrum and the map's glyphs were drawn (last frame)
    plot_transform: Option<egui_plot::PlotTransform>,
    map_hits: Vec<(Vec<egui::Pos2>, Glyph)>,
    mobiligram: MobiligramView,
    /// The crosslink plot (Circos) window
    circos: circos_view::CircosView,
    /// The protein network window
    network: network_view::NetworkView,
    /// Width of the match list; the divider next to it is dragged to change it
    list_width: f32,
}

/// Match list width: at start (and on double-clicking the divider), and its limits
const LIST_WIDTH: f32 = 380.0;
const MIN_LIST_WIDTH: f32 = 220.0;
/// Room the spectrum keeps when the list is widened
const MIN_SPECTRUM_WIDTH: f32 = 420.0;
/// Height of the match list and its divider
const LIST_HEIGHT: f32 = 560.0;

impl Default for Viewer {
    fn default() -> Self {
        Viewer {
            folder: String::new(),
            results: None,
            message: None,
            spectra: HashMap::new(),
            opening: None,
            loader: None,
            requested: HashSet::new(),
            picked: HashSet::new(),
            not_found: HashSet::new(),
            reading: None,
            runs: (0, 0),
            show_linear: true,
            show_pairs: true,
            show_loops: true,
            show_multi: true,
            present: [false; 4],
            targets_only: true,
            max_q: 0.01,
            search: String::new(),
            shown: Vec::new(),
            filter_key: String::new(),
            selected: None,
            scroll_to: None,
            list_scroll: (0.0, egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(LIST_WIDTH, LIST_HEIGHT))),
            model: Model::CidHcd,
            label_all: false,
            export: ExportSettings::default(),
            annotation: None,
            labels: Vec::new(),
            annotated: None,
            ions: Vec::new(),
            hovered_ion: None,
            pinned_ion: None,
            plot_transform: None,
            map_hits: Vec::new(),
            mobiligram: MobiligramView::default(),
            circos: circos_view::CircosView::default(),
            network: network_view::NetworkView::default(),
            list_width: LIST_WIDTH,
        }
    }
}

/// Colour of an ion series (unannotated peaks are grey)
fn series_color(series: Series) -> Color32 {
    match series {
        Series::B => Color32::from_rgb(31, 119, 180),
        Series::Y => Color32::from_rgb(214, 39, 40),
        Series::C => Color32::from_rgb(44, 160, 44),
        Series::Z => Color32::from_rgb(255, 127, 14),
        Series::A => Color32::from_rgb(148, 103, 189),
        Series::X => Color32::from_rgb(140, 86, 75),
        Series::Precursor => Color32::from_rgb(90, 90, 90),
        Series::Immonium => Color32::from_rgb(23, 190, 207),
        Series::Internal => Color32::from_rgb(227, 119, 194),
        Series::Other => Color32::from_rgb(188, 189, 34),
        Series::Stub(j) => stub_color(j as usize),
        Series::Diagnostic => DIAGNOSTIC,
    }
}

/// The crosslinker's diagnostic ions: a saturated violet no ion series or
/// stub uses (a's purple is greyer), readable on light and dark backgrounds
const DIAGNOSTIC: Color32 = Color32::from_rgb(124, 58, 237);

/// Colours of linker stubs (DSSO: A teal, T amber, S magenta), apart from the
/// ion series colours
const STUB_COLORS: [Color32; 6] = [
    Color32::from_rgb(0, 150, 136),
    Color32::from_rgb(230, 159, 0),
    Color32::from_rgb(204, 0, 153),
    Color32::from_rgb(86, 180, 233),
    Color32::from_rgb(120, 160, 0),
    Color32::from_rgb(160, 82, 45),
];

fn stub_color(stub: usize) -> Color32 {
    STUB_COLORS[stub % STUB_COLORS.len()]
}

const UNMATCHED: Color32 = Color32::from_rgb(175, 175, 175);

/// The scroll offset that shows row `row` whole, in a list of rows `pitch`
/// apart and `height` tall scrolled to `offset` with `view` of it in view;
/// `None` when it is in view already
fn scroll_into_view(row: usize, pitch: f32, height: f32, (offset, view): (f32, f32)) -> Option<f32> {
    let top = row as f32 * pitch;
    let bottom = top + height;
    if top < offset {
        Some(top)
    } else if bottom > offset + view {
        Some((bottom - view).max(0.0))
    } else {
        None
    }
}

impl Viewer {
    /// Read the results in `folder` (in the background); spectra are read
    /// as matches are picked
    pub fn open(&mut self, folder: &str) {
        self.folder = folder.to_string();
        self.results = None;
        self.spectra.clear();
        self.loader = None;
        self.requested.clear();
        self.picked.clear();
        self.not_found.clear();
        self.reading = None;
        self.runs = (0, 0);
        self.selected = None;
        self.scroll_to = None;
        self.annotation = None;
        self.annotated = None;
        self.filter_key.clear();
        self.mobiligram.points = None;
        self.mobiligram.file = None;
        self.message = Some((false, "reading the results…".into()));
        let (tx, rx) = channel();
        let path = PathBuf::from(folder);
        let _ = std::thread::Builder::new().name("results".into()).spawn(move || {
            let _ = tx.send(Results::load(&path));
            // Annotator's ontologies load on first use (about a third of a
            // second): here, rather than when the first match is shown
            std::sync::LazyLock::force(&mzcore::ontology::STATIC_ONTOLOGIES);
        });
        self.opening = Some(rx);
    }

    /// The results are read: list the matches, start the spectrum reader
    /// and show the best match
    fn loaded(&mut self, results: Results, ctx: &egui::Context) {
        let (linear, crosslinks) = results.matches.iter().fold((0, 0), |(l, x), m| match m.kind {
            Kind::Linear => (l + 1, x),
            _ => (l, x + 1),
        });
        self.message = Some((false, format!("{linear} linear and {crosslinks} crosslink matches")));
        self.present = [false; 4];
        for m in &results.matches {
            self.present[m.kind as usize] = true;
        }
        // Annotator's CID model includes MS-cleavable linker (DSSO / DSBU) stub ions
        self.model = Model::CidHcd;
        let results = Arc::new(results);
        self.loader = Some(loader::Loader::start(results.clone(), ctx.clone()));
        self.results = Some(results);
        self.refilter();
        self.selected = self.shown.first().copied();
    }

    /// Ask for spectra, unless they were asked for already: `now` for the
    /// match picked, otherwise after it (rows in view). A row in view of a
    /// run not open yet waits until the run is opened, which picking one of
    /// its matches does: so a match picked is asked for now even when its
    /// row was asked for before.
    fn request(&mut self, keys: Vec<SpectrumKey>, now: bool) {
        let Some(loader) = &self.loader else { return };
        let asked = if now { &mut self.picked } else { &mut self.requested };
        let keys: Vec<SpectrumKey> =
            keys.into_iter().filter(|k| !self.spectra.contains_key(k) && asked.insert(k.clone())).collect();
        if keys.is_empty() {
            return;
        }
        if now {
            keys.into_iter().for_each(|k| loader.send(loader::Request::Now(k)));
        } else {
            loader.send(loader::Request::Soon(keys));
        }
    }

    fn poll(&mut self, ctx: &egui::Context) {
        if let Some(rx) = &self.opening {
            match rx.try_recv() {
                Ok(result) => {
                    self.opening = None;
                    match result {
                        Ok(results) => self.loaded(results, ctx),
                        Err(e) => self.message = Some((true, e)),
                    }
                }
                Err(TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(50)),
                Err(TryRecvError::Disconnected) => {
                    self.opening = None;
                    self.message = Some((true, "could not read the results".into()));
                }
            }
        }
        let Some(loader) = &self.loader else { return };
        while let Ok(event) = loader.events.try_recv() {
            match event {
                loader::Event::Spectra(spectra) => self.spectra.extend(spectra),
                loader::Event::NotFound(keys) => self.not_found.extend(keys),
                loader::Event::Failed(e) => self.message = Some((true, e)),
                loader::Event::Busy(file) => self.reading = file,
                loader::Event::Runs { open, total } => self.runs = (open, total),
            }
        }
    }

    /// Wait for [`Viewer::open`] to finish (tests)
    #[cfg(test)]
    fn wait_until_open(&mut self) {
        if let Some(rx) = self.opening.take() {
            match rx.recv().unwrap() {
                Ok(results) => self.loaded(results, &egui::Context::default()),
                Err(e) => self.message = Some((true, e)),
            }
        }
    }

    /// Open `folder`, wait for it, and pick its best crosslink (tests)
    #[cfg(test)]
    pub(crate) fn open_and_pick(&mut self, folder: &str) {
        self.open(folder);
        self.wait_until_open();
        if let Some(results) = self.results.clone() {
            self.selected = self.shown.iter().copied().find(|&i| results.matches[i].kind == Kind::Crosslink);
        }
    }

    /// The match picked: its spectrum file and id, whether it is a crosslink
    /// (not a linear peptide), and whether the raw-data viewer reads its file
    /// (a timsTOF `.d` run or a Thermo `.raw` file)
    pub fn picked(&self) -> Option<(String, String, bool, bool)> {
        let m = self.results.as_ref()?.matches.get(self.selected?)?;
        let name = m.file.to_ascii_lowercase();
        let raw = name.trim_end_matches(['/', '\\']).ends_with(".d") || name.ends_with(".raw");
        Some((m.file.clone(), m.scan.clone(), m.kind != Kind::Linear, raw))
    }

    /// Whether the match picked is annotated (tests)
    #[cfg(test)]
    pub(crate) fn pick_annotated(&self) -> bool {
        self.selected.is_some_and(|i| self.annotated == Some((i, self.model)))
    }

    /// Whether matches of `kind` are listed (its check box)
    fn shows(&mut self, kind: Kind) -> &mut bool {
        match kind {
            Kind::Linear => &mut self.show_linear,
            Kind::Crosslink => &mut self.show_pairs,
            Kind::Loop => &mut self.show_loops,
            Kind::Multi => &mut self.show_multi,
        }
    }

    /// The Up and Down arrow keys pick the match above or below the one
    /// picked, and scroll it into view; not while a text box or another
    /// widget has the keyboard (egui then moves its focus with them)
    fn arrow_keys(&mut self, ctx: &egui::Context) {
        if self.shown.is_empty() || ctx.memory(|m| m.focused().is_some()) {
            return;
        }
        let (up, down) = ctx.input_mut(|i| {
            (
                i.count_and_consume_key(egui::Modifiers::NONE, egui::Key::ArrowUp),
                i.count_and_consume_key(egui::Modifiers::NONE, egui::Key::ArrowDown),
            )
        });
        let step = down as isize - up as isize;
        if up + down == 0 {
            return;
        }
        let last = self.shown.len() - 1;
        let row = match self.selected.and_then(|s| self.shown.iter().position(|&i| i == s)) {
            Some(row) => (row as isize + step).clamp(0, last as isize) as usize,
            // the match picked is filtered out (or none is): start at an end
            None if step >= 0 => 0,
            None => last,
        };
        self.selected = Some(self.shown[row]);
        self.scroll_to = Some(row);
    }

    /// Recompute the shown matches when a filter changed
    fn refilter(&mut self) {
        let key = format!(
            "{}{}{}{}{}{}{}",
            self.show_linear, self.show_pairs, self.show_loops, self.show_multi, self.targets_only, self.max_q, self.search
        );
        if key == self.filter_key {
            return;
        }
        self.filter_key = key;
        let Some(results) = &self.results else { return };
        let needle = self.search.to_ascii_uppercase();
        let mut shown: Vec<usize> = results
            .matches
            .iter()
            .enumerate()
            .filter(|(_, m)| match m.kind {
                Kind::Linear => self.show_linear,
                Kind::Crosslink => self.show_pairs,
                Kind::Loop => self.show_loops,
                Kind::Multi => self.show_multi,
            })
            .filter(|(_, m)| !self.targets_only || m.target)
            .filter(|(_, m)| m.spectrum_q <= self.max_q)
            .filter(|(_, m)| {
                needle.is_empty()
                    || m.peptide.to_ascii_uppercase().contains(&needle)
                    || m.partner.to_ascii_uppercase().contains(&needle)
                    || m.proteins.to_ascii_uppercase().contains(&needle)
                    || m.scan.contains(&self.search)
            })
            .map(|(i, _)| i)
            .collect();
        shown.sort_by(|&a, &b| results.matches[b].score.total_cmp(&results.matches[a].score));
        // files read whole (mzML, MGF) keep the spectra of every shown match
        if let Some(loader) = &self.loader {
            loader.send(loader::Request::Shown(shown.iter().map(|&i| results.matches[i].key()).collect()));
        }
        self.shown = shown;
    }

    /// The tab's contents; `lib` holds the crosslink plot's saved templates
    pub fn ui(&mut self, ui: &mut Ui, output_directory: &str, lib: &mut crate::library::Library) {
        self.poll(ui.ctx());
        ui.heading("Annotated spectra");
        ui.label(
            RichText::new(
                "Pick a match to see its spectrum annotated by Annotator's engine (mzcore / mzannotate, \
                 github.com/snijderlab/annotator), built into XNova; the Up and Down arrow keys step through \
                 the list. Spectra are read as Sage read them; for timsTOF that is the precursor's merged \
                 spectrum.",
            )
            .weak(),
        );
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 0.0;
            ui.label(
                RichText::new(
                    "When using these spectra or figures, please cite Annotator: Schulte et al., \
                     Anal. Chem. 2025, 97, 23120–23130, ",
                )
                .weak(),
            );
            ui.hyperlink_to("doi:10.1021/acs.analchem.5c02832", "https://doi.org/10.1021/acs.analchem.5c02832");
        });
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.label("Results folder");
            ui.add(egui::TextEdit::singleline(&mut self.folder).desired_width(460.0).hint_text("folder with results.json"));
            if ui.button("Browse…").clicked() {
                if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                    self.folder = dir.display().to_string();
                }
            }
            if ui
                .add_enabled(!output_directory.is_empty(), egui::Button::new("This search's folder"))
                .on_hover_text(output_directory)
                .clicked()
            {
                self.folder = output_directory.to_string();
            }
            if ui.button(RichText::new("Load").strong()).clicked() {
                let folder = self.folder.clone();
                self.open(&folder);
            }
        });
        if let Some((error, text)) = &self.message {
            let color = if *error { crate::theme::status_of(ui).bad } else { ui.visuals().weak_text_color() };
            ui.horizontal(|ui| {
                if self.opening.is_some() {
                    ui.spinner();
                }
                ui.label(RichText::new(text).color(color));
            });
        }
        let Some(results) = self.results.clone() else { return };

        ui.add_space(4.0);
        ui.horizontal_wrapped(|ui| {
            // any combination of the kinds of match; a kind not in the results is greyed out
            for (kind, label, tip) in [
                (Kind::Linear, "linear", "Linear peptides."),
                (Kind::Crosslink, "crosslinks", "Crosslinks of two peptides (XL in the list)."),
                (Kind::Loop, "loop-links", "Loop-links: both ends of a linker on one peptide (loop in the list)."),
                (
                    Kind::Multi,
                    "multivalent",
                    "Multivalent species: three or more peptides, or two joined by more than one linker \
                     (multi in the list).",
                ),
            ] {
                let present = self.present[kind as usize];
                ui.add_enabled(present, egui::Checkbox::new(self.shows(kind), label))
                    .on_hover_text(tip)
                    .on_disabled_hover_text(format!("No {label} in these results."));
            }
            ui.separator();
            ui.checkbox(&mut self.targets_only, "targets only")
                .on_hover_text("Crosslinks: target-target matches only.");
            ui.label("spectrum q ≤");
            crate::theme::number(ui, &mut self.max_q, 0.0..=1.0, 0.01, |d| d.max_decimals(3));
            ui.label("search");
            ui.add(egui::TextEdit::singleline(&mut self.search).desired_width(160.0).hint_text("peptide, protein, scan"));
            self.refilter();
            ui.label(RichText::new(format!("{} shown", self.shown.len())).weak());
            // spectra are read as matches are picked or come into view
            if let Some(file) = &self.reading {
                ui.spinner();
                ui.label(RichText::new(format!("reading spectra from {file}")).weak());
            } else if !self.spectra.is_empty() {
                ui.label(RichText::new(format!("{} spectra read", self.spectra.len())).weak()).on_hover_text(
                    "Spectra are read as you pick matches or scroll to them: timsTOF spectra one by one \
                     (as the search read them), mzML / MGF files whole, once.",
                );
            }
            let (open, total) = self.runs;
            if open < total {
                ui.label(RichText::new(format!("· opening runs {open} of {total}")).weak()).on_hover_text(
                    "timsTOF runs are opened in the background (about a second each), so that their spectra                      show at once; a run picked before its turn is opened right away.",
                );
            }
            ui.separator();
            let has_mobility = results.matches.iter().any(|m| m.ion_mobility.is_some());
            if ui
                .add_enabled(has_mobility, egui::Button::new("Mobiligram…"))
                .on_hover_text(
                    "Every precursor of the run by m/z and ion mobility (1/K0): marker shape by charge, \
                     colour by identification (crosslinks, linear peptides, unidentified). Export as SVG or PDF.",
                )
                .on_disabled_hover_text(
                    "Needs ion mobility: timsTOF (Bruker .d) data, searched with XNova 0.18 or later \
                     (crosslinks.sage.tsv with an ion_mobility column).",
                )
                .clicked()
            {
                self.mobiligram.open = true;
            }
            let has_crosslinks = results.matches.iter().any(|m| m.kind != Kind::Linear);
            if ui
                .add_enabled(has_crosslinks, egui::Button::new("Crosslink plot…"))
                .on_hover_text(
                    "The crosslinks as a circular (Circos-style) plot: proteins around the circle, a curve per \
                     crosslink, tracks for crosslinked residues, coverage and your annotations. Every colour, \
                     label and size can be changed; export as SVG, PDF, PNG or TIFF, or as Circos input files.",
                )
                .on_disabled_hover_text("Needs a crosslink search (crosslinks.sage.tsv).")
                .clicked()
            {
                self.circos.open = true;
            }
            if ui
                .add_enabled(has_crosslinks, egui::Button::new("Protein network…"))
                .on_hover_text(
                    "The crosslinked proteins as an interaction network: a node per protein, an edge per pair                      crosslinked. Look the proteins up in UniProt and STRING to colour them by complex, pathway,                      GO term or location, and the edges by known or new interaction; export as SVG, PDF, PNG or                      TIFF, for Cytoscape (.cyjs), as GraphML or as tables.",
                )
                .on_disabled_hover_text("Needs a crosslink search (crosslinks.sage.tsv).")
                .clicked()
            {
                self.network.open = true;
            }
            if ui
                .add_enabled(has_crosslinks, egui::Button::new("FDR figures"))
                .on_hover_text(format!(
                    "Target-decoy figures, as crosslink papers show them, into the results folder's {}\\ folder: \
                     the FDR scores of each FDR group (targets, target-decoy and decoy-decoy matches, and the \
                     1% CSM FDR), the unique crosslinks against the FDR, and, with entrapment proteins, the \
                     false share they estimate. SVG, PDF and PNG, with their numbers as TSV. Written after \
                     every crosslink search too.",
                    fdr::FOLDER
                ))
                .on_disabled_hover_text("Needs a crosslink search (crosslinks.sage.tsv).")
                .clicked()
            {
                let folder = std::path::PathBuf::from(&self.folder);
                self.message = Some(match fdr::write_figures(&folder) {
                    Ok((files, Some(_))) => (false, format!("wrote {} files to {}", files.len(), folder.join(fdr::FOLDER).display())),
                    Ok((_, None)) => (true, "no crosslink matches to draw".into()),
                    Err(e) => (true, format!("FDR figures not written: {e}")),
                });
            }
        });
        ui.add_space(4.0);
        self.arrow_keys(ui.ctx());

        ui.horizontal_top(|ui| {
            // the list may not squeeze the spectrum below its minimum (e.g. after the window shrank)
            let widest = (ui.available_width() - MIN_SPECTRUM_WIDTH).max(MIN_LIST_WIDTH);
            self.list_width = self.list_width.clamp(MIN_LIST_WIDTH, widest);
            self.match_list(ui, &results);
            self.divider(ui, widest);
            ui.vertical(|ui| self.spectrum_view(ui, &results));
        });

        if self.mobiligram.open {
            let view = &mut self.mobiligram;
            let points = view.points.get_or_insert_with(|| Arc::new(mobiligram::points(&results))).clone();
            let mut open = true;
            egui::Window::new("Mobiligram")
                .open(&mut open)
                .default_size([920.0, 680.0])
                .resizable(true)
                .show(ui.ctx(), |ui| view.ui(ui, &points));
            view.open = open;
        }
        if self.circos.open {
            let mut open = true;
            let folder = self.folder.clone();
            let view = &mut self.circos;
            egui::Window::new("Crosslink plot (Circos)")
                .open(&mut open)
                .default_size([1180.0, 800.0])
                .resizable(true)
                .show(ui.ctx(), |ui| view.ui(ui, &results, &folder, lib));
            view.open = open;
        }
        if self.network.open {
            let mut open = true;
            let folder = self.folder.clone();
            let view = &mut self.network;
            egui::Window::new("Protein network")
                .open(&mut open)
                .default_size([1220.0, 820.0])
                .resizable(true)
                .show(ui.ctx(), |ui| view.ui(ui, &results, &folder));
            view.open = open;
        }
    }

    /// The border between the match list and the spectrum: drag it to widen
    /// either side (up to `widest` for the list), double-click for the default
    fn divider(&mut self, ui: &mut Ui, widest: f32) {
        let (rect, response) = ui.allocate_exact_size(egui::vec2(10.0, LIST_HEIGHT), egui::Sense::click_and_drag());
        response.widget_info(|| egui::WidgetInfo::labeled(egui::WidgetType::Other, true, "Resize the match list"));
        let response = response
            .on_hover_cursor(egui::CursorIcon::ResizeHorizontal)
            .on_hover_text("Drag to resize the list; double-click to reset");
        if response.dragged() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
            self.list_width = (self.list_width + response.drag_delta().x).clamp(MIN_LIST_WIDTH, widest);
        }
        if response.double_clicked() {
            self.list_width = LIST_WIDTH.min(widest);
        }
        let active = response.hovered() || response.dragged();
        let stroke = if active {
            egui::Stroke::new(2.0f32, crate::theme::accent(ui))
        } else {
            ui.visuals().widgets.noninteractive.bg_stroke
        };
        let x = rect.center().x;
        ui.painter().vline(x, rect.y_range(), stroke);
        // a grip in the middle, so the border reads as something to grab
        let grip = if active { crate::theme::accent(ui) } else { ui.visuals().weak_text_color() };
        for dy in [-8.0f32, 0.0, 8.0] {
            ui.painter().circle_filled(egui::pos2(x, rect.center().y + dy), 1.8, grip);
        }
    }

    fn match_list(&mut self, ui: &mut Ui, results: &Results) {
        let row_height = ui.text_style_height(&egui::TextStyle::Body) + 6.0;
        let list = egui::Layout::top_down(egui::Align::LEFT);
        let width = self.list_width;
        let mut in_view: Vec<SpectrumKey> = Vec::new();
        ui.allocate_ui_with_layout(egui::vec2(width, LIST_HEIGHT), list, |ui| {
            ui.set_width(width);
            // one line per match (rows must be of equal height): long titles end in "…",
            // shown whole on hover or by widening the list
            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Truncate);
            let mut area = egui::ScrollArea::vertical()
                .id_salt("viewer_matches")
                .auto_shrink([false, false])
                .max_height(LIST_HEIGHT);
            // a row the arrow keys moved to: scroll just enough to show it whole
            if let Some(row) = self.scroll_to.take() {
                let pitch = row_height + ui.spacing().item_spacing.y;
                let (offset, view) = self.list_scroll;
                if let Some(offset) = scroll_into_view(row, pitch, row_height, (offset, view.height())) {
                    area = area.vertical_scroll_offset(offset);
                }
            }
            let out = area.show_rows(ui, row_height, self.shown.len(), |ui, rows| {
                    for &i in &self.shown[rows] {
                        let m = &results.matches[i];
                        in_view.push(m.key());
                        let tag = match m.kind {
                            Kind::Linear => "",
                            Kind::Crosslink => "XL ",
                            Kind::Loop => "loop ",
                            Kind::Multi => "multi ",
                        };
                        let text = format!("{tag}{}  {}+  q {:.3}", m.title(), m.charge, m.spectrum_q);
                        let response = ui
                            .selectable_label(self.selected == Some(i), text)
                            .on_hover_text(format!(
                                "{}\n{}\n{} scan {}\nscore {:.2}, spectrum q {:.4}, {} q {:.4}",
                                m.title(),
                                m.proteins,
                                m.file,
                                m.scan,
                                m.score,
                                m.spectrum_q,
                                if m.kind == Kind::Linear { "peptide" } else { "crosslink" },
                                m.q
                            ));
                        if response.clicked() {
                            self.selected = Some(i);
                        }
                    }
                });
            self.list_scroll = (out.state.offset.y, out.inner_rect);
        });
        // the spectra of the rows in view, after the one picked
        if let Some(i) = self.selected {
            self.request(vec![results.matches[i].key()], true);
        }
        self.request(in_view, false);
    }

    fn spectrum_view(&mut self, ui: &mut Ui, results: &Results) {
        let Some(i) = self.selected else {
            ui.label(RichText::new("Pick a match on the left.").weak());
            return;
        };
        let m = &results.matches[i];
        ui.horizontal_wrapped(|ui| {
            ui.label(crate::theme::bold(m.title()));
            let rank = if m.rank > 1 { format!(" · rank {}", m.rank) } else { String::new() };
            ui.label(
                RichText::new(format!(
                    "{}+ · {} scan {} · score {:.2} · spectrum q {:.4}{rank} · RT {:.2} min · \
                     mass {:.4} Da, {:+.1} ppm",
                    m.charge,
                    m.file,
                    m.scan,
                    m.score,
                    m.spectrum_q,
                    m.rt,
                    m.calcmass,
                    (m.expmass - m.calcmass) as f64 / m.calcmass.max(1.0) as f64 * 1e6
                ))
                .weak(),
            );
        });
        ui.horizontal(|ui| {
            ui.label("Fragmentation");
            egui::ComboBox::from_id_salt("viewer_model")
                .selected_text(self.model.label())
                .show_ui(ui, |ui| {
                    for model in Model::ALL {
                        ui.selectable_value(&mut self.model, model, model.label());
                    }
                })
                .response
                .on_hover_text(
                    "Annotator's fragmentation models. CID / HCD: b and y ions with neutral losses, and \
                     for MS-cleavable linkers (DSSO, DSBU) the cleaved stub ions. ETD, EThcD, EAD: c and z \
                     ions as well. All: every ion type (many coincidental matches).",
                );
            ui.checkbox(&mut self.label_all, "label all matched peaks");
            ui.label(RichText::new(format!("tolerance {}", tolerance_text(results.fragment_tol))).weak());
        });

        let key = m.key();
        let Some(peaks) = self.spectra.get(&key) else {
            if self.not_found.contains(&key) {
                ui.label(
                    RichText::new(format!("Spectrum {} is not in {} (was the file changed after the search?).", m.scan, m.file))
                        .color(crate::theme::status_of(ui).bad),
                );
            } else {
                ui.horizontal(|ui| {
                    ui.spinner();
                    // the first spectrum of a run waits for the run to be opened
                    let text = if !self.spectra.keys().any(|(f, _)| f == &m.file) {
                        format!("Opening {} (about a second for a timsTOF run)…", m.file)
                    } else {
                        "Reading the spectrum…".to_string()
                    };
                    ui.label(RichText::new(text).weak());
                });
            }
            return;
        };
        if self.annotated != Some((i, self.model)) {
            let proforma = results.proforma(m);
            self.annotation = Some(annotate(peaks, &proforma, m.charge, self.model, results.fragment_tol, results.link(m).as_ref()));
            self.labels = results.peptide_labels(m);
            self.annotated = Some((i, self.model));
            // another spectrum: its own ions (peak numbers change)
            self.ions = match &self.annotation {
                Some(Ok(a)) => highlight::ions(a),
                _ => Vec::new(),
            };
            self.hovered_ion = None;
            self.pinned_ion = None;
        }
        let Some(annotation) = &self.annotation else { return };
        let a = match annotation {
            Ok(a) => a,
            Err(e) => {
                ui.label(
                    RichText::new(format!("Could not annotate {}: {e}", results.proforma(m)))
                        .color(crate::theme::status_of(ui).bad),
                );
                return;
            }
        };
        let mut precursor = peaks
            .precursor_mz
            .map_or(String::new(), |mz| format!(" · precursor m/z {mz:.4}"));
        if let Some(im) = peaks.ion_mobility {
            precursor.push_str(&format!(" · ion mobility 1/K0 {im:.4} V·s/cm²"));
        }
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(&a.proforma).monospace());
            ui.label(
                RichText::new(format!(
                    "· {} of {} peaks annotated · {:.1}% of the intensity{precursor}",
                    a.explained_peaks,
                    a.peaks.len(),
                    100.0 * a.explained_intensity
                ))
                .weak(),
            );
        });
        // the peak or glyph under the pointer (last frame), else the one clicked:
        // its ions picked out in the spectrum, their residues framed in the map
        let focus = self.hovered_ion.or(self.pinned_ion);
        let hl = focus.map(|f| Highlight::of(&self.ions, f)).unwrap_or_default();
        let plot = spectrum_plot(ui, a, self.label_all, &hl);
        let range = plot.range;
        self.plot_transform = Some(plot.transform);
        // one line of one height either way, so the map below never moves under the pointer
        let line = if hl.is_empty() {
            RichText::new(
                "Hover over or click a labelled peak to frame its residues in the map below; hover over or \
                 click a hook or stub triangle in the map to pick out its peaks.",
            )
            .weak()
        } else {
            let pinned = if self.pinned_ion.is_some() && self.hovered_ion.is_none() {
                "   (clicked: click it again, or press Esc, to clear)"
            } else {
                ""
            };
            RichText::new(format!("{}{pinned}", hl.describe(a, &self.ions))).color(crate::theme::accent(ui))
        };
        ui.add(egui::Label::new(line).truncate());
        // wide maps (long peptides, protein labels) scroll rather than clip
        let (glyph, map_clicked, hits) = egui::ScrollArea::horizontal()
            .id_salt("viewer_map")
            .show(ui, |ui| coverage_view(ui, a, &self.labels, &hl))
            .inner;
        self.map_hits = hits;
        let hovered = plot.hovered.map(Focus::Peak).or(glyph.map(Focus::Glyph));
        if plot.clicked || map_clicked {
            // click a peak or glyph to keep it picked out; again (or elsewhere) to let go
            self.pinned_ion = if hovered == self.pinned_ion { None } else { hovered };
        }
        if self.pinned_ion.is_some() && ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.pinned_ion = None;
        }
        if hovered != self.hovered_ion {
            self.hovered_ion = hovered;
            ui.ctx().request_repaint();
        }
        legend(ui, a);

        // Figure export
        ui.add_space(4.0);
        let mut export = false;
        ui.horizontal_wrapped(|ui| {
            ui.label(crate::theme::bold("Export figure"));
            egui::ComboBox::from_id_salt("viewer_export_format")
                .selected_text(self.export.format.label())
                .show_ui(ui, |ui| {
                    for f in figure::Format::ALL {
                        ui.selectable_value(&mut self.export.format, f, f.label());
                    }
                })
                .response
                .on_hover_text(
                    "SVG / PDF: vector graphics, editable in Illustrator / Inkscape, any size. \
                     PNG / TIFF: rendered at the chosen resolution, 7 inches wide.",
                );
            ui.add_enabled_ui(!self.export.format.is_vector(), |ui| {
                egui::ComboBox::from_id_salt("viewer_export_dpi")
                    .selected_text(format!("{} dpi", self.export.dpi))
                    .show_ui(ui, |ui| {
                        for dpi in [300, 600, 1200] {
                            ui.selectable_value(&mut self.export.dpi, dpi, format!("{dpi} dpi"));
                        }
                    });
            });
            ui.checkbox(&mut self.export.background, "white background")
                .on_hover_text("Off: transparent background (PNG and TIFF with an alpha channel).");
            ui.checkbox(&mut self.export.title, "title")
                .on_hover_text("Peptides, charge, scan, retention time and ion mobility above the spectrum.");
            ui.checkbox(&mut self.export.map, "peptide map");
            ui.checkbox(&mut self.export.zoom, "current zoom")
                .on_hover_text("Export the m/z range shown above; off: the whole spectrum.");
            ui.add_enabled(self.pinned_ion.is_some(), egui::Checkbox::new(&mut self.export.picked, "picked ions"))
                .on_hover_text("Pick out the peak or map glyph clicked above, as on screen: its peaks in a band and its residues framed, the rest faded.")
                .on_disabled_hover_text("Click a peak or a glyph of the map to pick out its ions in the figure too.");
            export = ui.button("Save…").clicked();
        });
        if let Some((error, text)) = &self.export.message {
            let color = if *error { crate::theme::status_of(ui).bad } else { ui.visuals().weak_text_color() };
            ui.label(RichText::new(text).color(color));
        }
        if export {
            let mut title = format!("{} · {}+ · {} scan {} · RT {:.2} min", m.title(), m.charge, m.file, m.scan, m.rt);
            if let Some(im) = peaks.ion_mobility {
                title.push_str(&format!(" · 1/K0 {im:.3} V·s/cm²"));
            }
            let options = figure::FigureOptions {
                background: self.export.background,
                title: self.export.title.then_some(title),
                label_all: self.label_all,
                mz_range: if self.export.zoom { range } else { None },
                coverage: self.export.map,
                dpi: self.export.dpi,
                highlight: self.pinned_ion.filter(|_| self.export.picked).map(|f| Highlight::of(&self.ions, f)),
            };
            let svg = figure::svg(a, &options);
            let format = self.export.format;
            let name = figure_name(m, format.extension());
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(&name)
                .add_filter(format.label(), &[format.extension()])
                .save_file()
            {
                self.export.message = Some(match figure::export(&svg, format, options.dpi, options.background, &path) {
                    Ok(()) => (false, format!("Saved {}", path.display())),
                    Err(e) => (true, format!("Could not save {}: {e}", path.display())),
                });
            }
        }
        fragment_table(ui, a);
    }
}

/// Settings of the figure export
pub struct ExportSettings {
    format: figure::Format,
    dpi: u32,
    background: bool,
    title: bool,
    map: bool,
    zoom: bool,
    /// Pick out the ions clicked, as on screen
    picked: bool,
    message: Option<(bool, String)>,
}

impl Default for ExportSettings {
    fn default() -> Self {
        ExportSettings {
            format: figure::Format::Svg,
            dpi: 600,
            background: true,
            title: true,
            map: true,
            zoom: true,
            picked: true,
            message: None,
        }
    }
}

/// The mobiligram window: its precursors and export settings
struct MobiligramView {
    open: bool,
    /// Computed when the window first opens
    points: Option<Arc<Vec<mobiligram::Point>>>,
    /// Only this spectrum file (`None`: all)
    file: Option<String>,
    unidentified: bool,
    format: figure::Format,
    background: bool,
    title: bool,
    message: Option<(bool, String)>,
}

impl Default for MobiligramView {
    fn default() -> Self {
        MobiligramView {
            open: false,
            points: None,
            file: None,
            unidentified: true,
            format: figure::Format::Svg,
            background: true,
            title: true,
            message: None,
        }
    }
}

/// egui_plot's marker for a charge state's shape
fn plot_marker(shape: mobiligram::Shape) -> egui_plot::MarkerShape {
    use egui_plot::MarkerShape as M;
    use mobiligram::Shape;
    match shape {
        Shape::Cross => M::Plus,
        Shape::Circle => M::Circle,
        Shape::Triangle => M::Up,
        Shape::Square => M::Square,
        Shape::Diamond => M::Diamond,
        Shape::TriangleDown => M::Down,
    }
}

/// A charge-state marker drawn with the painter (for the key under the plot)
fn paint_marker(painter: &egui::Painter, c: egui::Pos2, shape: mobiligram::Shape, r: f32, stroke: egui::Stroke) {
    use mobiligram::Shape;
    let p = |x: f32, y: f32| egui::pos2(c.x + x * r, c.y + y * r);
    match shape {
        Shape::Circle => {
            painter.circle_stroke(c, r, stroke);
        }
        Shape::Square => {
            painter.rect_stroke(egui::Rect::from_center_size(c, egui::vec2(1.7 * r, 1.7 * r)), 0.0, stroke, egui::StrokeKind::Middle);
        }
        Shape::Diamond => {
            painter.add(egui::Shape::closed_line(vec![p(0.0, -1.15), p(1.15, 0.0), p(0.0, 1.15), p(-1.15, 0.0)], stroke));
        }
        Shape::Triangle => {
            painter.add(egui::Shape::closed_line(vec![p(0.0, -1.2), p(1.04, 0.6), p(-1.04, 0.6)], stroke));
        }
        Shape::TriangleDown => {
            painter.add(egui::Shape::closed_line(vec![p(0.0, 1.2), p(1.04, -0.6), p(-1.04, -0.6)], stroke));
        }
        Shape::Cross => {
            painter.line_segment([p(-1.0, 0.0), p(1.0, 0.0)], stroke);
            painter.line_segment([p(0.0, -1.0), p(0.0, 1.0)], stroke);
        }
    }
}

impl MobiligramView {
    fn ui(&mut self, ui: &mut Ui, points: &[mobiligram::Point]) {
        use mobiligram::{Class, Shape};
        let mut files: Vec<&str> = points.iter().map(|p| p.file.as_str()).collect();
        files.sort_unstable();
        files.dedup();
        let options = mobiligram::MobiligramOptions {
            background: self.background,
            title: None,
            unidentified: self.unidentified,
            file: self.file.clone(),
        };
        let shown = mobiligram::selected(points, &options);

        ui.horizontal_wrapped(|ui| {
            if files.len() > 1 {
                ui.label("file");
                egui::ComboBox::from_id_salt("mobiligram_file")
                    .selected_text(self.file.as_deref().unwrap_or("all files"))
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.file, None, "all files");
                        for f in &files {
                            ui.selectable_value(&mut self.file, Some(f.to_string()), *f);
                        }
                    });
            }
            ui.checkbox(&mut self.unidentified, "unidentified precursors")
                .on_hover_text("Also show the precursors with no match at 1% FDR (grey).");
            let crosslinks = shown.iter().filter(|p| p.class.is_crosslink()).count();
            let linear = shown.iter().filter(|p| p.class == Class::Linear).count();
            ui.label(
                RichText::new(format!("{} precursors · {crosslinks} crosslinks · {linear} linear peptides", shown.len())).weak(),
            );
        });

        let plot_height = (ui.available_height() - 70.0).max(320.0);
        Plot::new("mobiligram_plot")
            .height(plot_height)
            .legend(egui_plot::Legend::default().position(egui_plot::Corner::RightTop))
            .x_axis_label("m/z")
            .y_axis_label("1/K0 (V·s/cm²)")
            .label_formatter(|name, p| {
                let name = if name.is_empty() { String::new() } else { format!("{name}\n") };
                format!("{name}m/z {:.3}\n1/K0 {:.3}", p.x, p.y)
            })
            .show(ui, |plot_ui| {
                for class in Class::ALL {
                    let color = match class {
                        Class::Unidentified => class.color().gamma_multiply(0.6),
                        Class::Linear => class.color().gamma_multiply(0.5),
                        _ => class.color(),
                    };
                    for charge in 1..=6u8 {
                        let xy: Vec<[f64; 2]> = shown
                            .iter()
                            .filter(|p| p.class == class && p.charge.clamp(1, 6) == charge)
                            .map(|p| [p.mz, p.mobility as f64])
                            .collect();
                        if xy.is_empty() {
                            continue;
                        }
                        plot_ui.points(
                            egui_plot::Points::new(xy)
                                .name(class.label())
                                .color(color)
                                .shape(plot_marker(Shape::of(charge)))
                                .radius(if class.is_crosslink() { 4.0f32 } else { 2.5 }),
                        );
                    }
                }
            });

        // charge key: the shapes in use
        let mut charges: Vec<u8> = shown.iter().map(|p| p.charge.clamp(1, 6)).collect();
        charges.sort_unstable();
        charges.dedup();
        ui.horizontal(|ui| {
            ui.label("charge:");
            let stroke = egui::Stroke::new(1.3f32, ui.visuals().text_color());
            for charge in charges {
                let (rect, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
                paint_marker(ui.painter(), rect.center(), Shape::of(charge), 5.0, stroke);
                ui.label(if charge == 6 { "6+ and up".to_string() } else { format!("{charge}+") });
                ui.add_space(6.0);
            }
        });

        // export
        let mut save = false;
        ui.horizontal_wrapped(|ui| {
            ui.label(crate::theme::bold("Export"));
            egui::ComboBox::from_id_salt("mobiligram_format")
                .selected_text(self.format.label())
                .show_ui(ui, |ui| {
                    for f in [figure::Format::Svg, figure::Format::Pdf] {
                        ui.selectable_value(&mut self.format, f, f.label());
                    }
                });
            ui.checkbox(&mut self.background, "white background").on_hover_text("Off: transparent background.");
            ui.checkbox(&mut self.title, "title");
            save = ui.button("Save…").clicked();
        });
        if let Some((error, text)) = &self.message {
            let color = if *error { crate::theme::status_of(ui).bad } else { ui.visuals().weak_text_color() };
            ui.label(RichText::new(text).color(color));
        }
        if save {
            // the names a search uses: `<MS file>_MG` (also for all files when
            // there is only one), or `Combined_Mobiligram` for several
            let file = mobiligram::figure_file(points, self.file.as_deref());
            let name = mobiligram::figure_name(file.as_deref());
            let options = mobiligram::MobiligramOptions { file, ..options };
            let options = mobiligram::MobiligramOptions {
                title: self.title.then(|| mobiligram::title(points, &options)),
                ..options
            };
            let svg = mobiligram::svg(points, &options);
            let format = self.format;
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(format!("{name}.{}", format.extension()))
                .add_filter(format.label(), &[format.extension()])
                .save_file()
            {
                self.message = Some(match figure::export(&svg, format, 300, self.background, &path) {
                    Ok(()) => (false, format!("Saved {}", path.display())),
                    Err(e) => (true, format!("Could not save {}: {e}", path.display())),
                });
            }
        }
    }
}

/// File name for a figure: `GLEKVSTAAMQR-TDYHFPNEWKLIR_scan4321.svg`
fn figure_name(m: &model::Match, extension: &str) -> String {
    let plain = |p: &str| {
        let mut depth = 0;
        p.chars()
            .filter(|c| {
                match c {
                    '[' => depth += 1,
                    ']' => depth -= 1,
                    _ => return depth == 0 && c.is_ascii_alphabetic(),
                }
                false
            })
            .collect::<String>()
    };
    let peptides = if m.partner.is_empty() { plain(&m.peptide) } else { format!("{}-{}", plain(&m.peptide), plain(&m.partner)) };
    let scan: String = m.scan.chars().filter(|c| c.is_ascii_alphanumeric()).collect();
    let scan = if scan.len() > 24 { scan[scan.len() - 24..].to_string() } else { scan };
    format!("{peptides}_scan{scan}.{extension}")
}

fn tolerance_text(t: sage_core::mass::Tolerance) -> String {
    match t {
        sage_core::mass::Tolerance::Ppm(lo, hi) => format!("±{} ppm", lo.abs().max(hi.abs())),
        sage_core::mass::Tolerance::Da(lo, hi) => format!("±{} Da", lo.abs().max(hi.abs())),
        sage_core::mass::Tolerance::Pct(lo, hi) => format!("±{}%", lo.abs().max(hi.abs())),
    }
}

/// Peak label as shown: `y7`, or `2:b5` for the second peptide of a crosslink
fn label_text(a: &Annotation, label: &model::IonLabel) -> String {
    // parts of a multivalent species (`{2,3}+A`) name their peptides
    if a.coverage.len() > 1 && !label.text.starts_with('{') {
        format!("{}:{}", label.peptide + 1, label.text)
    } else {
        label.text.clone()
    }
}

/// The spectrum drawn: the m/z range shown (the zoom), where, and the
/// annotated peak under the pointer
struct PlotOut {
    range: Option<(f64, f64)>,
    transform: egui_plot::PlotTransform,
    hovered: Option<usize>,
    clicked: bool,
}

/// How near (points) the pointer must be to a peak, or a glyph of the map,
/// to pick it
const PICK: f32 = 6.0;

/// Height (points) of a row of labels of peaks picked out
const PICKED_ROW: f32 = 17.0;

/// Rows for labels so that none overlap: each label is `(x, width, y)`, its
/// centre and the top of its peak (points, y down), and sits `row` points
/// higher for each row up; each takes the lowest row clear of those before it
fn label_levels(labels: &[(f32, f32, f32)], row: f32) -> Vec<usize> {
    let mut placed: Vec<egui::Rect> = Vec::new();
    labels
        .iter()
        .map(|&(x, width, top)| {
            let at = |level: usize| {
                // a hair short of the row, so rows next to each other do not touch
                let bottom = top - level as f32 * row;
                egui::Rect::from_min_max(egui::pos2(x - width / 2.0 - 2.0, bottom - row + 1.0), egui::pos2(x + width / 2.0 + 2.0, bottom))
            };
            let level = (0..).find(|&l| !placed.iter().any(|r| r.intersects(at(l)))).unwrap_or(0);
            placed.push(at(level));
            level
        })
        .collect()
}

/// Draw the annotated spectrum, with the peaks of `hl` picked out: wider,
/// solid, outlined and labelled in bold over a band, the others faded
fn spectrum_plot(ui: &mut Ui, a: &Annotation, label_all: bool, hl: &Highlight) -> PlotOut {
    let max_mz = a.peaks.iter().map(|p| p.mz).fold(0.0, f64::max).max(1.0);
    let width = max_mz / 1500.0;
    let picking = !hl.peaks.is_empty();
    let accent = crate::theme::accent(ui);
    let mut by_series: HashMap<Option<Series>, Vec<Bar>> = HashMap::new();
    let mut picked: Vec<Bar> = Vec::new();
    for (i, p) in a.peaks.iter().enumerate() {
        let series = p.labels.first().map(|l| l.series);
        let color = series.map_or(UNMATCHED, series_color);
        let bar = Bar::new(p.mz, p.intensity as f64);
        if hl.peaks.contains(&i) {
            picked.push(bar.width(width * 3.0).fill(color).stroke(egui::Stroke::new(1.5_f32, color)));
        } else if picking {
            let faded = color.gamma_multiply(0.3);
            by_series.entry(series).or_default().push(bar.width(width).fill(faded.linear_multiply(0.2)).stroke(egui::Stroke::new(1.0_f32, faded)));
        } else {
            by_series.entry(series).or_default().push(bar.width(width));
        }
    }
    // Labels: matched peaks above 2% of the base peak, or all
    let threshold = if label_all { 0.0 } else { 0.02 * a.max_intensity };
    // the labels of the peaks picked out (every interpretation), left to right, and their widths
    let mut picked_labels: Vec<(usize, String, f32)> = hl
        .peaks
        .iter()
        .filter(|&&i| !a.peaks[i].labels.is_empty())
        .map(|&i| {
            let text = a.peaks[i].labels.iter().map(|l| label_text(a, l)).collect::<Vec<_>>().join(" / ");
            let width = ui.fonts(|f| f.layout_no_wrap(text.clone(), egui::FontId::proportional(13.0), Color32::WHITE).size().x);
            (i, text, width)
        })
        .collect();
    picked_labels.sort_by(|x, y| a.peaks[x.0].mz.total_cmp(&a.peaks[y.0].mz));
    let peaks = &a.peaks;
    let hover = |_: &str, point: &PlotPoint| -> String {
        // the peak nearest to the pointer
        let nearest = peaks
            .iter()
            .min_by(|x, y| (x.mz - point.x).abs().total_cmp(&(y.mz - point.x).abs()));
        match nearest {
            Some(p) if (p.mz - point.x).abs() < max_mz / 200.0 => {
                let mut text = format!("m/z {:.4}\nintensity {:.3e}", p.mz, p.intensity);
                for l in &p.labels {
                    let ppm = (p.mz - l.theoretical_mz) / l.theoretical_mz * 1e6;
                    text.push_str(&format!("\n{}  ({:.4}, {:+.1} ppm)", label_text(a, l), l.theoretical_mz, ppm));
                }
                text
            }
            _ => format!("m/z {:.2}", point.x),
        }
    };
    let mut series: Vec<(Option<Series>, Vec<Bar>)> = by_series.into_iter().collect();
    // unmatched first, so matched peaks are drawn on top
    series.sort_by_key(|(s, _)| s.map(|s| s.name()));
    let shown = Plot::new("viewer_spectrum")
        .height(360.0)
        .allow_scroll(false)
        .x_axis_label("m/z")
        .y_axis_label("intensity")
        .include_y(0.0)
        .include_y(a.max_intensity as f64 * 1.12)
        .label_formatter(hover)
        .show(ui, |plot| {
            // a band behind each peak picked out, seen at any zoom
            for &i in &hl.peaks {
                plot.vline(VLine::new(a.peaks[i].mz).color(accent.gamma_multiply(0.22)).width(10.0_f32));
            }
            for (s, bars) in series {
                let (color, name) = s.map_or((UNMATCHED, "unmatched"), |s| (series_color(s), s.name()));
                plot.bar_chart(BarChart::new(bars).color(color).name(name));
            }
            if !picked.is_empty() {
                plot.bar_chart(BarChart::new(picked).name("picked"));
            }
            // labels (faded while others are picked out)
            for p in a.peaks.iter().enumerate().filter(|(i, p)| !p.labels.is_empty() && p.intensity >= threshold && !hl.peaks.contains(i)).map(|(_, p)| p) {
                let l = &p.labels[0];
                let mut text = label_text(a, l);
                if p.labels.len() > 1 {
                    text.push('*');
                }
                let color = if picking { series_color(l.series).gamma_multiply(0.35) } else { series_color(l.series) };
                plot.text(
                    Text::new(PlotPoint::new(p.mz, p.intensity as f64), RichText::new(text).size(11.0))
                        .color(color)
                        .anchor(egui::Align2::CENTER_BOTTOM),
                );
            }
            // those picked out on top, in bold with every interpretation, stacked
            // where they would overlap
            let t = *plot.transform();
            let boxes: Vec<(f32, f32, f32)> = picked_labels
                .iter()
                .map(|(i, _, w)| {
                    let p = &a.peaks[*i];
                    (t.position_from_point_x(p.mz), *w, t.position_from_point_y(p.intensity as f64))
                })
                .collect();
            let per_point = t.dvalue_dpos()[1].abs();
            for ((i, text, _), level) in picked_labels.iter().zip(label_levels(&boxes, PICKED_ROW)) {
                let p = &a.peaks[*i];
                let y = p.intensity as f64 + level as f64 * PICKED_ROW as f64 * per_point;
                plot.text(
                    Text::new(PlotPoint::new(p.mz, y), RichText::new(text).size(13.0).strong())
                        .color(series_color(p.labels[0].series))
                        .anchor(egui::Align2::CENTER_BOTTOM),
                );
            }
            // the annotated peak under the pointer: the nearest across, up to its label above
            let pointer = plot.response().hover_pos()?;
            let t = plot.transform();
            a.peaks
                .iter()
                .enumerate()
                .filter(|(_, p)| !p.labels.is_empty())
                .map(|(i, p)| (i, (t.position_from_point_x(p.mz) - pointer.x).abs(), t.position_from_point_y(p.intensity as f64)))
                .filter(|&(_, dx, top)| dx <= PICK && pointer.y >= top - 22.0)
                .min_by(|x, y| x.1.total_cmp(&y.1))
                .map(|(i, ..)| i)
        });
    if shown.inner.is_some() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    }
    ui.label(
        RichText::new("Drag to pan, ctrl + scroll to zoom, double-click to reset. * = more than one interpretation (hover).")
            .weak()
            .small(),
    );
    let bounds = shown.transform.bounds();
    PlotOut {
        range: Some((bounds.min()[0].max(0.0), bounds.max()[0])),
        transform: shown.transform,
        hovered: shown.inner,
        clicked: shown.response.clicked(),
    }
}

/// Width and height of one residue in the coverage map
const CELL: egui::Vec2 = egui::vec2(18.0, 30.0);
/// Room above and below a peptide row for nested stub hooks
const PAD: f32 = 12.0;
/// Width of the "peptide 1" column, and of one that names proteins
const LABEL_W: f32 = 76.0;
const PROTEIN_LABEL_W: f32 = 236.0;

fn label_width(labels: &[model::PeptideLabel]) -> f32 {
    if labels.iter().any(|l| !l.protein.is_empty()) {
        PROTEIN_LABEL_W
    } else {
        LABEL_W
    }
}

/// `text` on one line at most `width` wide: when longer, shortened in the
/// middle, so both ends stay (`DNA-directed RNA … subunit RPB2`)
fn one_line(painter: &egui::Painter, text: &str, font: egui::FontId, color: Color32, width: f32) -> Arc<egui::Galley> {
    let layout = |t: String| painter.layout_no_wrap(t, font.clone(), color);
    let whole = layout(text.to_string());
    if whole.size().x <= width {
        return whole;
    }
    // whole words, the end first (it says which subunit, which isoform)
    let words: Vec<&str> = text.split(' ').filter(|w| !w.is_empty()).collect();
    let join = |h: usize, t: usize| format!("{} … {}", words[..h].join(" "), words[words.len() - t..].join(" "));
    if words.len() >= 3 && layout(join(1, 1)).size().x <= width {
        let (mut h, mut t) = (1, 1);
        loop {
            let mut grew = false;
            if h + t + 1 < words.len() && layout(join(h, t + 1)).size().x <= width {
                t += 1;
                grew = true;
            }
            if h + t + 1 < words.len() && layout(join(h + 1, t)).size().x <= width {
                h += 1;
                grew = true;
            }
            if !grew {
                return layout(join(h, t));
            }
        }
    }
    // else by characters
    let chars: Vec<char> = text.chars().collect();
    let shortened = |keep: usize| -> String {
        let head = keep.div_ceil(2);
        let tail = keep - head;
        let mut t: String = chars[..head].iter().collect::<String>().trim_end().to_string();
        t.push_str(" … ");
        t.extend(chars[chars.len() - tail..].iter().collect::<String>().trim_start().chars());
        t
    };
    // the most characters that fit (galleys are cached, so this is cheap)
    let (mut lo, mut hi) = (0, chars.len());
    while lo < hi {
        let mid = (lo + hi).div_ceil(2);
        if layout(shortened(mid)).size().x <= width {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    layout(shortened(lo))
}

/// The label left of a peptide row, centred on `y`: `peptide 1 · RPO21`
/// (the gene), the protein's name, and the link residues' positions in the
/// protein (`K1246`). Hover: every protein the peptide is in, its residues
/// and links there. Just the title when the proteins are not known.
fn peptide_label(ui: &mut Ui, painter: &egui::Painter, left: f32, y: f32, width: f32, title: &str, label: Option<&model::PeptideLabel>) {
    let text_color = ui.visuals().text_color();
    let Some(l) = label.filter(|l| !l.protein.is_empty()) else {
        painter.text(egui::pos2(left, y), egui::Align2::LEFT_CENTER, title, egui::FontId::proportional(14.0), text_color);
        return;
    };
    let w = width - 12.0;
    let lines = [
        (format!("{title} · {}", l.protein), egui::FontId::proportional(14.0), text_color, -16.0),
        (l.name.clone(), egui::FontId::proportional(12.0), ui.visuals().weak_text_color(), 0.0),
        (l.sites.clone(), egui::FontId::proportional(12.5), crate::theme::accent(ui), 15.0),
    ];
    for (text, font, color, dy) in lines {
        if text.is_empty() {
            continue;
        }
        let galley = one_line(painter, &text, font, color, w);
        painter.galley(egui::pos2(left, y + dy - galley.size().y / 2.0), galley, color);
    }
    let area = egui::Rect::from_min_max(egui::pos2(left, y - 25.0), egui::pos2(left + w, y + 24.0));
    ui.interact(area, ui.id().with(("peptide_label", title)), egui::Sense::hover()).on_hover_text(&l.detail);
}

/// A hook at a residue corner: N-terminal ions over its right (ending after
/// it), C-terminal ions under its left (starting at it). `level` 0 is a plain
/// ion; stub ions nest outward at levels 1, 2, ... Picked out: thicker, on a
/// halo. Returns its three points (for the pointer).
fn hook(painter: &egui::Painter, r: egui::Rect, n_term: bool, level: usize, color: Color32, picked: bool) -> Vec<egui::Pos2> {
    let out = 3.0 * level as f32;
    let (corner, down, back) = if n_term {
        (egui::pos2(r.right() + out * 0.6, r.top() + 3.0 - out), egui::vec2(0.0, 9.0 + out), egui::vec2(-6.0 - out * 0.6, 0.0))
    } else {
        (egui::pos2(r.left() - out * 0.6, r.bottom() - 3.0 + out), egui::vec2(0.0, -9.0 - out), egui::vec2(6.0 + out * 0.6, 0.0))
    };
    let points = vec![corner + back, corner, corner + down];
    if picked {
        painter.add(egui::Shape::line(points.clone(), egui::Stroke::new(9.0_f32, color.gamma_multiply(0.3))));
    }
    let stroke = egui::Stroke::new(if picked { 3.5_f32 } else { 2.0 }, color);
    painter.line_segment([corner, corner + down], stroke);
    painter.line_segment([corner, corner + back], stroke);
    points
}

/// Drawing the peptide map: what to pick out, and where its glyphs are drawn
/// (for the pointer)
struct MapCtx<'h> {
    hl: &'h Highlight,
    accent: Color32,
    /// Each glyph's outline: a point, or a line through its points
    hits: Vec<(Vec<egui::Pos2>, Glyph)>,
    /// The map, to hover over and click
    response: Option<egui::Response>,
    /// Its part right of the peptide labels (where the stub summary shows)
    area: Option<egui::Rect>,
}

impl MapCtx<'_> {
    fn add(&mut self, response: egui::Response) {
        self.response = Some(match self.response.take() {
            Some(r) => r.union(response),
            None => response,
        });
    }

    /// Whether `glyph` is picked out, and its colour: as is, or faded while
    /// other ions are picked out
    fn look(&self, glyph: &Glyph, color: Color32) -> (bool, Color32) {
        let picked = self.hl.glyphs.contains(glyph);
        (picked, if self.hl.is_empty() || picked { color } else { color.gamma_multiply(0.3) })
    }

    /// A stub triangle (and its name, `names` right of it) that stands for
    /// `glyph`: ringed when picked out, faded while others are
    #[allow(clippy::too_many_arguments)]
    fn stub_glyph(&mut self, painter: &egui::Painter, glyph: Glyph, center: egui::Pos2, up: bool, color: Color32, name: &str, font: egui::FontId) -> egui::Rect {
        let (picked, color) = self.look(&glyph, color);
        if picked {
            painter.circle(center, 10.0, self.accent.gamma_multiply(0.18), egui::Stroke::new(1.6_f32, self.accent));
        }
        triangle(painter, center, up, color);
        let text = painter.text(center + egui::vec2(8.0, 0.0), egui::Align2::LEFT_CENTER, name, font, color);
        self.hits.push((vec![center, text.right_center()], glyph));
        text
    }
}

/// How far `p` is from a glyph's outline
fn glyph_distance(p: egui::Pos2, points: &[egui::Pos2]) -> f32 {
    if let [only] = points {
        return p.distance(*only);
    }
    points
        .windows(2)
        .map(|w| {
            let (a, ab) = (w[0], w[1] - w[0]);
            let t = ((p - a).dot(ab) / ab.length_sq().max(1e-6)).clamp(0.0, 1.0);
            p.distance(a + ab * t)
        })
        .fold(f32::INFINITY, f32::min)
}

/// The glyph nearest to `p`, if within reach
fn glyph_at(hits: &[(Vec<egui::Pos2>, Glyph)], p: egui::Pos2) -> Option<Glyph> {
    hits.iter()
        .map(|(points, g)| (glyph_distance(p, points), *g))
        .filter(|(d, _)| *d <= PICK)
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|(_, g)| g)
}

/// One peptide row starting at `origin` (top left of its first residue):
/// residues, plain backbone hooks and the hooks of stub-carrying ions. The
/// residues of the ions picked out are framed and in bold, their hooks thicker.
fn draw_peptide(painter: &egui::Painter, origin: egui::Pos2, a: &Annotation, peptide: usize, linked: &[usize], text_color: Color32, m: &mut MapCtx) {
    let c = &a.coverage[peptide];
    let font = egui::FontId::monospace(16.0);
    for range in m.hl.ranges(peptide) {
        let frame = egui::Rect::from_min_max(
            origin + egui::vec2(CELL.x * range.start as f32 + 1.0, 2.0),
            origin + egui::vec2(CELL.x * range.end as f32 - 1.0, CELL.y - 2.0),
        );
        painter.rect(frame, 4.0, m.accent.gamma_multiply(0.14), egui::Stroke::new(1.6_f32, m.accent), egui::StrokeKind::Inside);
    }
    for (i, residue) in c.residues.iter().enumerate() {
        let r = egui::Rect::from_min_size(origin + egui::vec2(CELL.x * i as f32, 0.0), CELL);
        if linked.contains(&i) {
            painter.rect_filled(r.shrink2(egui::vec2(1.0, 6.0)), 3.0, text_color.gamma_multiply(0.18));
        }
        if m.hl.has_residue(peptide, i) {
            // bold: drawn twice, a hair apart
            for dx in [0.0, 0.8] {
                painter.text(r.center() + egui::vec2(dx, 0.0), egui::Align2::CENTER_CENTER, residue, font.clone(), m.accent);
            }
        } else {
            painter.text(r.center(), egui::Align2::CENTER_CENTER, residue, font.clone(), text_color);
        }
        for (n_term, seen, series) in [(true, c.n_term[i], Series::B), (false, c.c_term[i], Series::Y)] {
            if seen {
                let glyph = Glyph::Hook { peptide, n_term, residue: i };
                let (picked, color) = m.look(&glyph, series_color(series));
                let points = hook(painter, r, n_term, 0, color, picked);
                m.hits.push((points, glyph));
            }
        }
        // stub-carrying ions, one nested hook per stub
        for n_term in [true, false] {
            let mut stubs: Vec<usize> = a
                .stub_ions
                .iter()
                .filter(|s| s.peptide == peptide)
                .filter(|s| match s.kind {
                    StubIonKind::NTerm(j) => n_term && j == i,
                    StubIonKind::CTerm(j) => !n_term && j == i,
                    StubIonKind::Peptide | StubIonKind::Part { .. } => false,
                })
                .flat_map(|s| s.stubs.iter().copied())
                .collect();
            stubs.sort_unstable();
            stubs.dedup();
            for (level, stub) in stubs.into_iter().enumerate() {
                let glyph = Glyph::StubHook { peptide, n_term, residue: i, stub };
                let (picked, color) = m.look(&glyph, stub_color(stub));
                let points = hook(painter, r, n_term, level + 1, color, picked);
                m.hits.push((points, glyph));
            }
        }
    }
}

/// Filled triangle with its tip toward `up` (the peptide carrying the stub)
fn triangle(painter: &egui::Painter, center: egui::Pos2, up: bool, color: Color32) {
    let (tip, base) = if up { (-5.0, 4.0) } else { (5.0, -4.0) };
    let points = vec![
        center + egui::vec2(0.0, tip),
        center + egui::vec2(-5.0, base),
        center + egui::vec2(5.0, base),
    ];
    painter.add(egui::Shape::convex_polygon(points, color, egui::Stroke::NONE));
}

fn backbone_text(a: &Annotation, peptide: usize) -> String {
    let c = &a.coverage[peptide];
    let seen = c.n_term.iter().zip(&c.c_term).filter(|(n, c)| **n || **c).count();
    format!("{seen} of {} positions with a backbone ion", c.residues.len())
}

/// The stub ions found, per peptide and stubs carried, for the tooltip of
/// the map; then the parts of a multivalent species freed by one linker
fn stub_summary(a: &Annotation, link: &model::Link) -> String {
    let ion_text = |s: &model::StubIon| {
        let observed = a.peaks[s.peak].mz;
        let ppm = (observed - s.theoretical_mz) / s.theoretical_mz * 1e6;
        format!("{} {observed:.4} ({ppm:+.1} ppm)", s.text)
    };
    let mut lines = Vec::new();
    for peptide in 0..a.coverage.len() {
        let mut groups: Vec<(&Vec<usize>, Vec<String>)> = Vec::new();
        for s in a.stub_ions.iter().filter(|s| s.peptide == peptide && !matches!(s.kind, StubIonKind::Part { .. })) {
            match groups.iter_mut().find(|(stubs, _)| *stubs == &s.stubs) {
                Some((_, ions)) => ions.push(ion_text(s)),
                None => groups.push((&s.stubs, vec![ion_text(s)])),
            }
        }
        groups.sort_by(|x, y| x.0.cmp(y.0));
        for (stubs, ions) in groups {
            let what = match stubs.as_slice() {
                [j] => {
                    let stub = &link.stubs[*j];
                    format!("{} ({}, {:+.4} Da)", stub.name, stub.description, stub.mass)
                }
                many => many.iter().map(|&j| link.stubs[j].name.as_str()).collect::<Vec<_>>().join("+"),
            };
            lines.push(format!("peptide {} + {what}: {}", peptide + 1, ions.join(", ")));
        }
    }
    for s in &a.stub_ions {
        if let StubIonKind::Part { link: e, .. } = s.kind {
            lines.push(format!("XL{} broken, the rest held together: {}", e + 1, ion_text(s)));
        }
    }
    if lines.is_empty() {
        "No stub ions found in this spectrum.".into()
    } else {
        lines.join("
")
    }
}

/// Residues of each peptide with the backbone ions seen, drawn as in
/// Annotator: a hook over the right of a residue for an N-terminal (a/b/c)
/// ion ending there, one under the left for a C-terminal (x/y/z) ion starting
/// there. Crosslinked pairs are joined by a bridge between their linked
/// residues; loop-links by a bracket. The residues and glyphs of `hl` are
/// picked out. Returns the glyph under the pointer, whether the map was
/// clicked, and where each glyph was drawn.
fn coverage_view(
    ui: &mut Ui,
    a: &Annotation,
    labels: &[model::PeptideLabel],
    hl: &Highlight,
) -> (Option<Glyph>, bool, Vec<(Vec<egui::Pos2>, Glyph)>) {
    let mut m = MapCtx { hl, accent: crate::theme::accent(ui), hits: Vec::new(), response: None, area: None };
    match &a.link {
        Some(link) if link.kind == Kind::Crosslink && a.coverage.len() == 2 => crosslink_map(ui, a, link, labels, &mut m),
        Some(link) if link.kind == Kind::Loop && a.coverage.len() == 1 => loop_map(ui, a, link, labels, &mut m),
        Some(link) if link.kind == Kind::Multi && a.coverage.len() >= 2 && !link.links.is_empty() => {
            species_map(ui, a, link, labels, &mut m)
        }
        _ => {
            for k in 0..a.coverage.len() {
                ui.horizontal(|ui| {
                    let width = CELL.x * a.coverage[k].residues.len() as f32;
                    let (rect, response) = ui.allocate_exact_size(egui::vec2(width, CELL.y + 2.0 * PAD), egui::Sense::click());
                    let painter = ui.painter_at(rect.expand(4.0));
                    draw_peptide(&painter, rect.min + egui::vec2(0.0, PAD), a, k, &[], ui.visuals().text_color(), &mut m);
                    m.add(response);
                    ui.label(RichText::new(format!("  {}", backbone_text(a, k))).weak());
                });
            }
        }
    }
    let Some(response) = m.response.take() else { return (None, false, m.hits) };
    let pointer = response.hover_pos();
    let glyph = pointer.and_then(|p| glyph_at(&m.hits, p));
    let clicked = response.clicked();
    if glyph.is_some() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    } else if let (Some(link), Some(area), Some(p)) = (&a.link, m.area, pointer) {
        // off the glyphs: every stub ion found
        if !link.stubs.is_empty() && area.contains(p) {
            response.on_hover_text(stub_summary(a, link));
        }
    }
    (glyph, clicked, m.hits)
}

/// Two peptides, their linked residues aligned and joined by a bridge. On the
/// bridge, a triangle per stub found on the whole peptide (the doublet
/// peaks), pointing to the peptide that carries it; around the residues,
/// stub-carrying fragment ions as nested hooks in the stub's colour.
fn crosslink_map(ui: &mut Ui, a: &Annotation, link: &model::Link, labels: &[model::PeptideLabel], m: &mut MapCtx) {
    let (s0, s1) = (link.sites[0].1, link.sites[1].1);
    let shift = s0.max(s1);
    let (o0, o1) = ((shift - s0) as f32, (shift - s1) as f32);
    let (n0, n1) = (a.coverage[0].residues.len() as f32, a.coverage[1].residues.len() as f32);
    let cells = (o0 + n0).max(o1 + n1);
    let row_h = CELL.y + 2.0 * PAD;
    let bridge_h = 54.0;
    let label_w = label_width(labels);
    let size = egui::vec2(label_w + CELL.x * cells + 330.0, 2.0 * row_h + bridge_h);
    let (rect, response) = ui.allocate_exact_size(size, egui::Sense::click());
    m.add(response);
    m.area = Some(rect.with_min_x(rect.left() + label_w - 6.0));
    let painter = ui.painter_at(rect.expand(4.0));
    let text_color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let small = egui::FontId::proportional(12.0);

    let x0 = rect.left() + label_w;
    let top0 = rect.top() + PAD;
    let top1 = rect.top() + row_h + bridge_h + PAD;
    for (k, top, offset) in [(0, top0, o0), (1, top1, o1)] {
        peptide_label(ui, &painter, rect.left(), top + CELL.y / 2.0, label_w, &format!("peptide {}", k + 1), labels.get(k));
        let origin = egui::pos2(x0 + CELL.x * offset, top);
        draw_peptide(&painter, origin, a, k, &[link.sites[k].1], text_color, m);
        let end = x0 + CELL.x * cells + 14.0;
        painter.text(egui::pos2(end, top + CELL.y / 2.0), egui::Align2::LEFT_CENTER, backbone_text(a, k), small.clone(), weak);
    }

    // the bridge between the linked residues
    let bx = x0 + CELL.x * (shift as f32 + 0.5);
    let (y_top, y_bottom) = (top0 + CELL.y - 2.0, top1 + 2.0);
    painter.line_segment([egui::pos2(bx, y_top), egui::pos2(bx, y_bottom)], egui::Stroke::new(3.0_f32, weak));
    painter.text(
        egui::pos2(bx - 10.0, (y_top + y_bottom) / 2.0),
        egui::Align2::RIGHT_CENTER,
        &link.linker,
        egui::FontId::proportional(13.0),
        text_color,
    );

    // stubs seen on the whole peptides: near each end of the bridge
    for (k, y, up) in [(0, y_top + 13.0, true), (1, y_bottom - 13.0, false)] {
        let mut stubs: Vec<usize> = a
            .stub_ions
            .iter()
            .filter(|s| s.peptide == k && s.kind == StubIonKind::Peptide)
            .map(|s| s.stub)
            .collect();
        stubs.sort_unstable();
        stubs.dedup();
        let mut x = bx + 12.0;
        for stub in stubs {
            let glyph = Glyph::Stub { peptide: k, stub, link: None };
            let name = m.stub_glyph(&painter, glyph, egui::pos2(x, y), up, stub_color(stub), &link.stubs[stub].name, small.clone());
            x = name.right() + 12.0;
        }
    }
}

/// Multivalent species: the stubs found at the `peptide` end of link `e`:
/// the parts freed when only that linker broke, and a peptide with no other
/// link with its stub (its doublet)
pub(super) fn bridge_end_stubs(a: &Annotation, link: &model::Link, e: usize, peptide: usize) -> Vec<usize> {
    let single = link.ends_of(peptide).len() == 1;
    let mut stubs: Vec<usize> = a
        .stub_ions
        .iter()
        .filter(|s| s.peptide == peptide)
        .filter(|s| match s.kind {
            StubIonKind::Part { link, .. } => link as usize == e,
            StubIonKind::Peptide => single,
            _ => false,
        })
        .map(|s| s.stub)
        .collect();
    stubs.sort_unstable();
    stubs.dedup();
    stubs
}

/// Multivalent species: the stub sets found on a peptide with two or more
/// link residues, freed whole (its triplet peaks)
pub(super) fn peptide_stub_sets(a: &Annotation, link: &model::Link, peptide: usize) -> Vec<Vec<usize>> {
    if link.ends_of(peptide).len() < 2 {
        return Vec::new();
    }
    let mut sets: Vec<Vec<usize>> = a
        .stub_ions
        .iter()
        .filter(|s| s.peptide == peptide && s.kind == StubIonKind::Peptide)
        .map(|s| s.stubs.clone())
        .collect();
    sets.sort();
    sets.dedup();
    sets
}

/// Height of the gap between two peptide rows (the bridges)
const GAP: f32 = 54.0;
/// Spacing of the lanes of bridges between rows that are not neighbours
const LANE: f32 = 12.0;

/// A multivalent species: its peptides as rows, each link residue shaded
/// and joined to its partner by a bridge (`XLn`, as `#XLn` in the ProForma).
/// MS-cleavable linkers: on each bridge, a triangle per stub found where
/// that linker broke (pointing at the side carrying it), after a peptide
/// with two or more links its peptide + stubs peaks, and around the residues
/// the stub-carrying fragment ions as nested hooks.
fn species_map(ui: &mut Ui, a: &Annotation, link: &model::Link, labels: &[model::PeptideLabel], m: &mut MapCtx) {
    let lengths: Vec<usize> = a.coverage.iter().map(|c| c.residues.len()).collect();
    let l = species::layout(&lengths, &link.links);
    let rows = l.rows.len() as f32;
    let row_h = CELL.y + 2.0 * PAD;
    let lanes_w = if l.lanes > 0 { 14.0 + LANE * l.lanes as f32 } else { 0.0 };
    let label_w = label_width(labels);
    let size = egui::vec2(label_w + CELL.x * l.cells as f32 + lanes_w + 380.0, rows * row_h + (rows - 1.0) * GAP);
    ui.label(
        RichText::new(format!(
            "{} {} linkers: XL1–XL{} as #XL1… in the ProForma above",
            link.links.len(),
            link.linker,
            link.links.len()
        ))
        .weak()
        .small(),
    );
    let (rect, response) = ui.allocate_exact_size(size, egui::Sense::click());
    m.add(response);
    m.area = Some(rect.with_min_x(rect.left() + label_w - 6.0));
    let painter = ui.painter_at(rect.expand(4.0));
    let text_color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let small = egui::FontId::proportional(12.0);

    let x0 = rect.left() + label_w;
    let top = |row: usize| rect.top() + PAD + row as f32 * (row_h + GAP);
    let x_of = |row: usize, residue: usize| x0 + CELL.x * (l.column(row, residue) as f32 + 0.5);
    let cells_end = x0 + CELL.x * l.cells as f32;
    let text_x = cells_end + lanes_w + 14.0;
    for (row, &k) in l.rows.iter().enumerate() {
        let y = top(row);
        peptide_label(ui, &painter, rect.left(), y + CELL.y / 2.0, label_w, &format!("peptide {}", k + 1), labels.get(k));
        let origin = egui::pos2(x0 + CELL.x * l.offsets[row] as f32, y);
        draw_peptide(&painter, origin, a, k, &link.ends_of(k), text_color, m);
        // a peptide with two or more links, freed whole with its stubs
        let mut x = text_x;
        for set in peptide_stub_sets(a, link, k) {
            let glyph = Glyph::Stubs { peptide: k, stubs: highlight::stub_mask(&set) };
            let start = egui::pos2(x + 5.0, y + CELL.y / 2.0);
            for &stub in &set {
                triangle(&painter, egui::pos2(x + 5.0, y + CELL.y / 2.0), true, m.look(&glyph, stub_color(stub)).1);
                x += 11.0;
            }
            let names = set.iter().map(|&j| link.stubs[j].name.as_str()).collect::<Vec<_>>().join("+");
            let (picked, color) = m.look(&glyph, weak);
            let r = painter.text(egui::pos2(x + 2.0, y + CELL.y / 2.0), egui::Align2::LEFT_CENTER, names, small.clone(), color);
            if picked {
                let frame = egui::Rect::from_min_max(start - egui::vec2(10.0, 11.0), r.right_center() + egui::vec2(5.0, 11.0));
                painter.rect_stroke(frame, 6.0, egui::Stroke::new(1.6_f32, m.accent), egui::StrokeKind::Outside);
            }
            m.hits.push((vec![start, r.right_center()], glyph));
            x = r.right() + 12.0;
        }
        painter.text(egui::pos2(x, y + CELL.y / 2.0), egui::Align2::LEFT_CENTER, backbone_text(a, k), small.clone(), weak);
    }

    let stroke = egui::Stroke::new(3.0_f32, weak);
    for b in &l.bridges {
        let (xu, yu) = (x_of(b.upper.0, b.upper.1), top(b.upper.0) + CELL.y - 2.0);
        let (xl, yl) = (x_of(b.lower.0, b.lower.1), top(b.lower.0) + 2.0);
        let name = format!("XL{}", b.link + 1);
        // where the bridge is near each end
        let (x_upper_end, x_lower_end) = match b.lane {
            None => {
                painter.line_segment([egui::pos2(xu, yu), egui::pos2(xl, yl)], stroke);
                let mid = egui::pos2((xu + xl) / 2.0, (yu + yl) / 2.0);
                painter.text(mid - egui::vec2(9.0, 0.0), egui::Align2::RIGHT_CENTER, &name, egui::FontId::proportional(13.0), text_color);
                let at = |y: f32| xu + (xl - xu) * (y - yu) / (yl - yu);
                (at(yu + 13.0), at(yl - 13.0))
            }
            Some(lane) => {
                // down into the gap, along a lane right of the rows, up into the gap above
                let x_lane = cells_end + 14.0 + LANE * lane as f32;
                let y1 = top(b.upper.0) + CELL.y + PAD + GAP / 2.0 + 4.0 * lane as f32;
                let y2 = top(b.lower.0) - PAD - GAP / 2.0 - 4.0 * lane as f32;
                let points = [(xu, yu), (xu, y1), (x_lane, y1), (x_lane, y2), (xl, y2), (xl, yl)];
                for w in points.windows(2) {
                    painter.line_segment([egui::pos2(w[0].0, w[0].1), egui::pos2(w[1].0, w[1].1)], stroke);
                }
                painter.text(
                    egui::pos2((xu + x_lane) / 2.0, y1 - 3.0),
                    egui::Align2::CENTER_BOTTOM,
                    &name,
                    egui::FontId::proportional(13.0),
                    text_color,
                );
                (xu, xl)
            }
        };
        // the stubs found where this linker broke, at each end
        for ((row, _), x, y, up) in [(b.upper, x_upper_end, yu + 13.0, true), (b.lower, x_lower_end, yl - 13.0, false)] {
            let mut x = x + 12.0;
            for stub in bridge_end_stubs(a, link, b.link, l.rows[row]) {
                let glyph = Glyph::Stub { peptide: l.rows[row], stub, link: Some(b.link) };
                let r = m.stub_glyph(&painter, glyph, egui::pos2(x, y), up, stub_color(stub), &link.stubs[stub].name, small.clone());
                x = r.right() + 12.0;
            }
        }
    }
}

/// One peptide with a bracket under it joining its two linked residues
fn loop_map(ui: &mut Ui, a: &Annotation, link: &model::Link, labels: &[model::PeptideLabel], m: &mut MapCtx) {
    let (i0, i1) = (link.sites[0].1.min(link.sites[1].1), link.sites[0].1.max(link.sites[1].1));
    let n = a.coverage[0].residues.len() as f32;
    let row_h = CELL.y + 2.0 * PAD;
    let label_w = label_width(labels);
    let (rect, response) = ui.allocate_exact_size(egui::vec2(label_w + CELL.x * n + 330.0, row_h + 24.0), egui::Sense::click());
    m.add(response);
    m.area = Some(rect.with_min_x(rect.left() + label_w - 6.0));
    let painter = ui.painter_at(rect.expand(4.0));
    let text_color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let x0 = rect.left() + label_w;
    let top = rect.top() + PAD;
    peptide_label(ui, &painter, rect.left(), top + CELL.y / 2.0, label_w, "loop-link", labels.first());
    draw_peptide(&painter, egui::pos2(x0, top), a, 0, &[i0, i1], text_color, m);
    let (xa, xb) = (x0 + CELL.x * (i0 as f32 + 0.5), x0 + CELL.x * (i1 as f32 + 0.5));
    let (y0, y1) = (top + CELL.y + 4.0, top + CELL.y + PAD + 8.0);
    let stroke = egui::Stroke::new(3.0_f32, weak);
    painter.line_segment([egui::pos2(xa, y0), egui::pos2(xa, y1)], stroke);
    painter.line_segment([egui::pos2(xa, y1), egui::pos2(xb, y1)], stroke);
    painter.line_segment([egui::pos2(xb, y1), egui::pos2(xb, y0)], stroke);
    painter.text(egui::pos2((xa + xb) / 2.0, y1 + 3.0), egui::Align2::CENTER_TOP, &link.linker, egui::FontId::proportional(12.0), text_color);
    painter.text(
        egui::pos2(x0 + CELL.x * n + 14.0, top + CELL.y / 2.0),
        egui::Align2::LEFT_CENTER,
        backbone_text(a, 0),
        egui::FontId::proportional(12.0),
        weak,
    );
}

fn legend(ui: &mut Ui, a: &Annotation) {
    let mut present: Vec<Series> = a
        .peaks
        .iter()
        .flat_map(|p| p.labels.iter().map(|l| l.series))
        .filter(|s| !matches!(s, Series::Stub(_) | Series::Diagnostic))
        .collect();
    present.sort_by_key(|s| s.name());
    present.dedup();
    ui.horizontal_wrapped(|ui| {
        for s in present {
            ui.label(RichText::new(format!("■ {}", s.name())).color(series_color(s)));
        }
        ui.label(RichText::new("■ unmatched").color(UNMATCHED));
        // the linker's stubs, dimmed when none of its ions was found
        if let Some(link) = &a.link {
            if !link.stubs.is_empty() {
                ui.separator();
                ui.label("stubs:");
                for (j, stub) in link.stubs.iter().enumerate() {
                    let found = a.stub_ions.iter().filter(|s| s.stubs.contains(&j)).count();
                    let text = format!("■ {} {} {:+.3}", stub.name, stub.description, stub.mass);
                    let label = if found > 0 {
                        RichText::new(text).color(stub_color(j))
                    } else {
                        RichText::new(text).color(stub_color(j).gamma_multiply(0.35))
                    };
                    ui.label(label).on_hover_text(format!("{found} ions with this stub"));
                }
            }
            // the crosslinker's diagnostic ions, dimmed when not found
            if !link.linker_ions.is_empty() {
                ui.separator();
                ui.label("diagnostic:");
                for (i, ion) in link.linker_ions.iter().enumerate() {
                    let hits: Vec<String> = a
                        .diagnostic_ions
                        .iter()
                        .filter(|h| h.ion == i)
                        .map(|h| format!("{} at m/z {:.4} (intensity {:.3e})", h.text, h.theoretical_mz, a.peaks[h.peak].intensity))
                        .collect();
                    let color = if hits.is_empty() { DIAGNOSTIC.gamma_multiply(0.35) } else { DIAGNOSTIC };
                    let what = match ion.kind {
                        sage_core::crosslink::LinkerIonKind::Ion => format!("m/z {:.4}", ion.mass),
                        sage_core::crosslink::LinkerIonKind::Partner => format!("the other peptide {:+.4} Da", ion.mass),
                    };
                    let found = if hits.is_empty() { "not found".to_string() } else { format!("found: {}", hits.join(", ")) };
                    let description = if ion.description.is_empty() { String::new() } else { format!("{}\n", ion.description) };
                    ui.label(RichText::new(format!("■ {}", ion.name)).color(color))
                        .on_hover_text(format!("{description}{what}\n{found}"));
                }
            }
        }
    });
}

fn fragment_table(ui: &mut Ui, a: &Annotation) {
    egui::CollapsingHeader::new("Matched fragments")
        .id_salt("viewer_fragments")
        .show(ui, |ui| {
            egui::ScrollArea::vertical().id_salt("viewer_fragment_rows").max_height(240.0).show(ui, |ui| {
                egui::Grid::new("viewer_fragment_grid").striped(true).num_columns(5).show(ui, |ui| {
                    for h in ["ion", "theoretical m/z", "observed m/z", "error (ppm)", "intensity"] {
                        ui.label(crate::theme::bold(h));
                    }
                    ui.end_row();
                    for p in &a.peaks {
                        for l in &p.labels {
                            ui.label(RichText::new(label_text(a, l)).color(series_color(l.series)));
                            ui.label(format!("{:.4}", l.theoretical_mz));
                            ui.label(format!("{:.4}", p.mz));
                            ui.label(format!("{:+.1}", (p.mz - l.theoretical_mz) / l.theoretical_mz * 1e6));
                            ui.label(format!("{:.3e}", p.intensity));
                            ui.end_row();
                        }
                    }
                });
            });
        });
}

#[cfg(test)]
mod test {
    use super::*;
    use std::path::Path;

    /// Lay out the coverage map of a cleaved DSSO crosslink headlessly and
    /// look at what it draws
    #[test]
    fn crosslink_map_draws_bridge_and_stub_glyphs() {
        let (_, a) = model::test::cleaved_dsso();
        let ctx = egui::Context::default();
        let output = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                coverage_view(ui, &a, &[], &Highlight::default());
            });
        });
        let (mut triangles, mut segments, mut texts) = (Vec::new(), Vec::new(), Vec::new());
        for clipped in &output.shapes {
            match &clipped.shape {
                egui::Shape::Path(path) if path.closed && path.points.len() == 3 => triangles.push(path.fill),
                egui::Shape::LineSegment { stroke, .. } => segments.push(stroke.color),
                egui::Shape::Text(text) => texts.push((text.galley.text().to_string(), text.fallback_color)),
                _ => {}
            }
        }
        // P+A and P+S on both peptides: four triangles in the A and S colours
        assert_eq!(triangles.len(), 4, "{triangles:?}");
        assert_eq!(triangles.iter().filter(|c| **c == stub_color(0)).count(), 2);
        assert_eq!(triangles.iter().filter(|c| **c == stub_color(2)).count(), 2);
        // the S stub hooks (y4-y6+S of peptide 2: two segments each)
        assert_eq!(segments.iter().filter(|c| **c == stub_color(2)).count(), 6);
        // the bridge, labelled with the linker; both peptides and the stub names
        assert!(texts.iter().any(|(t, _)| t == "DSSO"), "{texts:?}");
        assert!(texts.iter().any(|(t, _)| t == "peptide 1") && texts.iter().any(|(t, _)| t == "peptide 2"));
        // the stub names next to the triangles, in the stub colour
        assert_eq!(texts.iter().filter(|(t, c)| t == "A" && *c == stub_color(0)).count(), 2);
        assert_eq!(texts.iter().filter(|(t, c)| t == "S" && *c == stub_color(2)).count(), 2);
        assert!(segments.len() >= 7, "bridge and hooks");
    }

    /// A protein name too long for the label keeps both ends
    #[test]
    fn long_names_are_shortened_in_the_middle() {
        let ctx = egui::Context::default();
        let mut shown = (String::new(), 0.0f32);
        let mut short = String::new();
        for _ in 0..2 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    let font = egui::FontId::proportional(12.0);
                    let g = one_line(ui.painter(), "DNA-directed RNA polymerases I, II, and III subunit RPABC1", font.clone(), Color32::GRAY, 200.0);
                    shown = (g.text().to_string(), g.size().x);
                    short = one_line(ui.painter(), "Test protein", font, Color32::GRAY, 200.0).text().to_string();
                });
            });
        }
        let (text, width) = shown;
        assert!(width <= 200.0, "{width}");
        assert!(text.starts_with("DNA-directed") && text.ends_with("subunit RPABC1") && text.contains(" … "), "{text}");
        // cut between words
        assert!(text.split(" … ").all(|part| "DNA-directed RNA polymerases I, II, and III subunit RPABC1".contains(part)), "{text}");
        assert_eq!(short, "Test protein");
    }

    /// The labels left of the peptides: `peptide 1 · gene`, the protein's
    /// name and the link residues' positions in the protein
    #[test]
    fn maps_label_peptides_with_their_proteins() {
        let label = |gene: &str, sites: &str| model::PeptideLabel {
            protein: gene.into(),
            name: "DNA-directed RNA polymerase II subunit RPB1".into(),
            sites: sites.into(),
            detail: "sp|P04050|RPB1_YEAST: …".into(),
        };
        let texts = |a: &Annotation, labels: &[model::PeptideLabel]| {
            let ctx = egui::Context::default();
            let output = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    coverage_view(ui, a, labels, &Highlight::default());
                });
            });
            output
                .shapes
                .iter()
                .filter_map(|c| match &c.shape {
                    egui::Shape::Text(t) => Some(t.galley.text().to_string()),
                    _ => None,
                })
                .collect::<Vec<_>>()
        };
        let (_, pair) = model::test::cleaved_dsso();
        let shown = texts(&pair, &[label("RPO21", "K1246"), label("RPB2", "K1102")]);
        for t in ["peptide 1 · RPO21", "peptide 2 · RPB2", "K1246", "K1102"] {
            assert!(shown.iter().any(|s| s == t), "{t} in {shown:?}");
        }
        // the name, shortened in the middle if it does not fit
        assert!(shown.iter().any(|s| s.starts_with("DNA-directed") && s.ends_with("subunit RPB1")), "{shown:?}");
        let (_, multi) = model::test::cleaved_multi();
        let shown = texts(&multi, &[label("RPO21", "K9"), label("RPB2", "T3, K12"), label("RPO21", "K25")]);
        for t in ["peptide 3 · RPO21", "T3, K12", "K25"] {
            assert!(shown.iter().any(|s| s == t), "{t} in {shown:?}");
        }
        // proteins not known: the plain title
        assert!(texts(&pair, &[]).iter().any(|s| s == "peptide 1"));
    }

    /// The map of a cleaved DSSO `a1b1c` species: both links drawn and
    /// labelled, the stubs where each linker broke, the triplet peaks of the
    /// middle peptide and its stub-carrying y ions as hooks
    #[test]
    fn species_map_draws_every_link_and_its_stubs() {
        let (_, a) = model::test::cleaved_multi();
        let ctx = egui::Context::default();
        let output = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                coverage_view(ui, &a, &[], &Highlight::default());
            });
        });
        let (mut triangles, mut segments, mut texts) = (Vec::new(), Vec::new(), Vec::new());
        for clipped in &output.shapes {
            match &clipped.shape {
                egui::Shape::Path(path) if path.closed && path.points.len() == 3 => triangles.push(path.fill),
                egui::Shape::LineSegment { stroke, .. } => segments.push(stroke.color),
                egui::Shape::Text(text) => texts.push(text.galley.text().to_string()),
                _ => {}
            }
        }
        for t in ["peptide 1", "peptide 2", "peptide 3", "XL1", "XL2", "A+S", "S+S"] {
            assert!(texts.iter().any(|x| x == t), "{t} in {texts:?}");
        }
        // XL1: peptide 1 + A, + S and {2,3} + A; XL2: {1,2} + S and peptide 3 + A;
        // after peptide 2: A+S and S+S
        assert_eq!(triangles.len(), 9, "{triangles:?}");
        // y8+S (K19) and y17+A+S (K10 and K19): S hooks at two residues, an A hook at one
        assert_eq!(segments.iter().filter(|c| **c == stub_color(2)).count(), 4);
        assert_eq!(segments.iter().filter(|c| **c == stub_color(0)).count(), 2);
    }

    /// Timings on a real results folder (`SAGE_GUI_RESULTS=<folder>`): the
    /// mobiligrams written after a search (into a copy of the folder), and
    /// the viewer from "Load" to the first spectrum shown. `SAGE_GUI_FIGURES`
    /// saves a render of a multivalent species.
    #[test]
    #[ignore]
    fn real_folder_timing() {
        use egui_kittest::Harness;
        use std::time::Instant;
        let folder = std::env::var("SAGE_GUI_RESULTS").expect("set SAGE_GUI_RESULTS");
        let copy = std::env::temp_dir().join(format!("sage-gui-timing-{}", std::process::id()));
        std::fs::create_dir_all(&copy).unwrap();
        for name in ["results.json", "results.sage.tsv", "crosslinks.sage.tsv"] {
            let _ = std::fs::copy(Path::new(&folder).join(name), copy.join(name));
        }
        let t = Instant::now();
        let written = mobiligram::write_figures(&copy).unwrap();
        println!("mobiligrams: {} files in {:.2?}", written.len(), t.elapsed());
        std::fs::remove_dir_all(&copy).unwrap();

        let mut viewer = Viewer::default();
        let t = Instant::now();
        viewer.open(&folder);
        viewer.wait_until_open();
        println!("results read in {:.2?}: {} shown", t.elapsed(), viewer.shown.len());
        let results = viewer.results.clone().unwrap();
        // the best multivalent species, picked as a user would
        let multi = viewer.shown.iter().copied().find(|&i| results.matches[i].kind == Kind::Multi);
        viewer.selected = multi.or(viewer.selected);
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1500.0, 1500.0)).build_ui_state(
            move |ui, v: &mut Viewer| {
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                egui::ScrollArea::vertical().show(ui, |ui| v.ui(ui, "", &mut crate::library::Library::default()));
            },
            viewer,
        );
        let t = Instant::now();
        let key = results.matches[harness.state().selected.unwrap()].key();
        while !harness.state().spectra.contains_key(&key) && t.elapsed().as_secs() < 60 {
            harness.step();
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        println!("first spectrum ({} scan {}) shown after {:.2?}", key.0, key.1, t.elapsed());
        // another spectrum of the same run, now open
        let other = harness
            .state()
            .shown
            .iter()
            .map(|&i| results.matches[i].key())
            .find(|k| k.0 == key.0 && !harness.state().spectra.contains_key(k));
        if let Some(other) = other {
            let i = harness.state().shown.iter().copied().find(|&i| results.matches[i].key() == other).unwrap();
            harness.state_mut().selected = Some(i);
            let t = Instant::now();
            while !harness.state().spectra.contains_key(&other) && t.elapsed().as_secs() < 60 {
                harness.step();
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
            println!("next spectrum of the run shown after {:.2?}", t.elapsed());
            harness.state_mut().selected = multi;
        }
        harness.run_steps(4);
        let state = harness.state();
        if let Some(Ok(a)) = &state.annotation {
            println!("{}: {} stub ions: {:?}", a.proforma, a.stub_ions.len(), a.stub_ions.iter().map(|s| &s.text).collect::<Vec<_>>());
        }
        println!("labels: {:#?}", harness.state().labels);
        if let Ok(out) = std::env::var("SAGE_GUI_FIGURES") {
            std::fs::create_dir_all(&out).unwrap();
            harness.render().unwrap().save(Path::new(&out).join("viewer_multivalent.png")).unwrap();
            // the best pair crosslink and loop-link too
            for (kind, name) in [(Kind::Crosslink, "viewer_crosslink.png"), (Kind::Loop, "viewer_loop.png")] {
                let Some(i) = harness.state().shown.iter().copied().find(|&i| results.matches[i].kind == kind) else { continue };
                harness.state_mut().selected = Some(i);
                let t = Instant::now();
                while harness.state().annotated != Some((i, harness.state().model)) && t.elapsed().as_secs() < 30 {
                    harness.step();
                    std::thread::sleep(std::time::Duration::from_millis(5));
                }
                harness.run_steps(4);
                println!("{name}: {:#?}", harness.state().labels);
                harness.render().unwrap().save(Path::new(&out).join(name)).unwrap();
            }
        }
    }

    /// Pictures of ions picked out both ways on a real crosslink, with the
    /// pointer moved as a user would: onto a peak, a hook and a stub
    /// triangle, and a peak clicked. `SAGE_GUI_RESULTS=<folder>
    /// SAGE_GUI_FIGURES=<out>`; `SAGE_GUI_PICK=n` takes the n-th best crosslink.
    #[test]
    #[ignore]
    fn ion_highlight_pictures() {
        use egui_kittest::Harness;
        let folder = std::env::var("SAGE_GUI_RESULTS").expect("set SAGE_GUI_RESULTS");
        let out = std::path::PathBuf::from(std::env::var("SAGE_GUI_FIGURES").expect("set SAGE_GUI_FIGURES"));
        std::fs::create_dir_all(&out).unwrap();
        let pick: usize = std::env::var("SAGE_GUI_PICK").ok().and_then(|p| p.parse().ok()).unwrap_or(0);
        let mut viewer = Viewer::default();
        viewer.open(&folder);
        viewer.wait_until_open();
        let results = viewer.results.clone().unwrap();
        let i = viewer.shown.iter().copied().filter(|&i| results.matches[i].kind == Kind::Crosslink).nth(pick).unwrap();
        viewer.selected = Some(i);
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1500.0, 1250.0)).build_ui_state(
            move |ui, v: &mut Viewer| {
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                egui::ScrollArea::vertical().show(ui, |ui| v.ui(ui, "", &mut crate::library::Library::default()));
            },
            viewer,
        );
        let t = std::time::Instant::now();
        while harness.state().annotated != Some((i, harness.state().model)) && t.elapsed().as_secs() < 90 {
            harness.step();
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        harness.run_steps(4);
        let shot = |h: &mut Harness<'_, Viewer>, name: &str| {
            h.render().unwrap().save(out.join(name)).unwrap();
            println!("{}", out.join(name).display());
        };
        let point = |h: &mut Harness<'_, Viewer>, at: egui::Pos2| {
            h.input_mut().events.push(egui::Event::PointerMoved(at));
            h.run_steps(4);
        };
        shot(&mut harness, "highlight_0_none.png");
        let (ions, peaks, transform, first_hits) = {
            let v = harness.state();
            let Some(Ok(a)) = &v.annotation else { panic!("not annotated") };
            println!("{} · {} ions", a.proforma, v.ions.len());
            (v.ions.clone(), a.peaks.clone(), v.plot_transform.unwrap(), v.map_hits.clone())
        };
        let intensity = |ion: &highlight::Ion| peaks[ion.peak].intensity;
        let at_peak = |p: usize| transform.position_from_point(&PlotPoint::new(peaks[p].mz, peaks[p].intensity as f64 * 0.5));

        // 1. the pointer on a peak: the most intense backbone ion, and one holding both peptides
        let hooks = || ions.iter().filter(|i| matches!(i.glyph, Some(Glyph::Hook { .. })));
        let strongest = hooks().max_by(|x, y| intensity(x).total_cmp(&intensity(y))).expect("a backbone ion");
        point(&mut harness, at_peak(strongest.peak));
        assert_eq!(harness.state().hovered_ion, Some(Focus::Peak(strongest.peak)), "the peak under the pointer");
        println!("peak: {} {:?}", strongest.text, strongest.residues);
        let texts = |p: usize| peaks[p].labels.iter().map(|l| format!("{} ({:.4})", l.text, l.theoretical_mz)).collect::<Vec<_>>();
        println!("its labels at {:.4}: {:?}", peaks[strongest.peak].mz, texts(strongest.peak));
        for p in (0..peaks.len()).filter(|&p| peaks[p].labels.iter().any(|l| l.series == Series::Internal)).take(12) {
            println!("internal at {:.4}: {:?}", peaks[p].mz, texts(p));
        }
        shot(&mut harness, "highlight_1_peak.png");
        if let Some(both) = hooks().filter(|i| i.residues.len() > 1).max_by(|x, y| intensity(x).total_cmp(&intensity(y))) {
            point(&mut harness, at_peak(both.peak));
            println!("peak holding both peptides: {} {:?}", both.text, both.residues);
            shot(&mut harness, "highlight_2_peak_both_peptides.png");
        }

        // 2. the pointer on a glyph: the hook with the most peaks, a stub triangle, a stub hook
        let peaks_of = |g: Glyph| Highlight::of(&ions, Focus::Glyph(g)).peaks.len();
        for (name, wanted) in [
            ("highlight_3_hook.png", 0),
            ("highlight_4_stub_triangle.png", 1),
            ("highlight_5_stub_hook.png", 2),
        ] {
            let hit = first_hits
                .iter()
                .filter(|(_, g)| match wanted {
                    0 => matches!(g, Glyph::Hook { .. }),
                    1 => matches!(g, Glyph::Stub { .. }),
                    _ => matches!(g, Glyph::StubHook { .. }),
                })
                .max_by_key(|(_, g)| peaks_of(*g));
            let Some(&(_, g)) = hit else { continue };
            // where it is drawn now (the map does not move), on the hook's corner or the triangle
            let points = harness.state().map_hits.iter().find(|(_, h)| *h == g).unwrap().0.clone();
            assert_eq!(points, hit.unwrap().0, "the map stays put whatever is picked out");
            let at = if points.len() == 3 { points[1] } else { points[0] };
            point(&mut harness, at);
            assert_eq!(harness.state().hovered_ion, Some(Focus::Glyph(g)), "the glyph under the pointer");
            println!("{name}: {g:?}: {} peaks", peaks_of(g));
            shot(&mut harness, name);
        }

        // 3. a peak clicked stays picked out with the pointer away
        let at = at_peak(strongest.peak);
        point(&mut harness, at);
        for pressed in [true, false] {
            harness.input_mut().events.push(egui::Event::PointerButton {
                pos: at,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: Default::default(),
            });
            harness.step();
        }
        point(&mut harness, egui::pos2(5.0, 1240.0));
        assert_eq!(harness.state().pinned_ion, Some(Focus::Peak(strongest.peak)));
        shot(&mut harness, "highlight_6_clicked.png");

        // 4. the figure exported with the ion clicked picked out
        {
            let v = harness.state();
            let Some(Ok(a)) = &v.annotation else { panic!("not annotated") };
            let options = figure::FigureOptions {
                background: true,
                title: Some(results.matches[i].title()),
                label_all: false,
                mz_range: None,
                coverage: true,
                dpi: 150,
                highlight: v.pinned_ion.map(|f| Highlight::of(&v.ions, f)),
            };
            let image = figure::rasterize(&figure::svg(a, &options), 150).unwrap();
            image.save(out.join("highlight_7_figure.png")).unwrap();
            println!("{}", out.join("highlight_7_figure.png").display());
        }

        // 5. a multivalent species: the pointer on a triangle by a bridge, or after a row
        let species: Vec<usize> = harness.state().shown.iter().copied().filter(|&i| results.matches[i].kind == Kind::Multi).take(30).collect();
        for j in species {
            harness.state_mut().selected = Some(j);
            let t = std::time::Instant::now();
            while harness.state().annotated != Some((j, harness.state().model)) && t.elapsed().as_secs() < 60 {
                harness.step();
                std::thread::sleep(std::time::Duration::from_millis(5));
            }
            point(&mut harness, egui::pos2(5.0, 1240.0));
            let hits = harness.state().map_hits.clone();
            let Some((points, g)) = hits.iter().find(|(_, g)| matches!(g, Glyph::Stubs { .. })).or_else(|| hits.iter().find(|(_, g)| matches!(g, Glyph::Stub { link: Some(_), .. }))) else { continue };
            point(&mut harness, points[0]);
            assert_eq!(harness.state().hovered_ion, Some(Focus::Glyph(*g)));
            println!("multivalent {}: {g:?}", results.matches[j].title());
            shot(&mut harness, "highlight_8_multivalent.png");
            break;
        }
    }

    /// A row in view of a run not open yet waits for the run to be opened;
    /// picking that match later must still ask for it now (it was never read
    /// before: the match stayed on "Reading the spectrum…")
    #[test]
    fn a_match_picked_is_asked_for_now_even_when_its_row_was_asked_for() {
        let (loader, requests) = loader::Loader::fake();
        let mut viewer = Viewer::default();
        viewer.loader = Some(loader);
        let key = ("run_2.d".to_string(), "133000".to_string());
        viewer.request(vec![key.clone()], false);
        viewer.request(vec![key.clone()], true);
        // asked for once each way, however often the frames ask
        viewer.request(vec![key.clone()], false);
        viewer.request(vec![key.clone()], true);
        let sent: Vec<loader::Request> = requests.try_iter().collect();
        assert!(
            matches!(&sent[..], [loader::Request::Soon(rows), loader::Request::Now(picked)] if rows == &vec![key.clone()] && picked == &key),
            "{sent:?}"
        );
        // a spectrum already read is not asked for
        viewer.spectra.insert(("run_1.d".into(), "1".into()), Peaks::default());
        viewer.request(vec![("run_1.d".into(), "1".into())], true);
        assert!(requests.try_recv().is_err());
    }

    /// Pick entries across the whole match list as a user would, and time
    /// each until its spectrum is annotated and shown: the top 100 rows, 400
    /// spread over the list, every multivalent species and loop-link, and a
    /// match of every run (`SAGE_GUI_RESULTS=<folder>`; `SAGE_GUI_WAIT_RUNS`
    /// waits until every run is open). Fails if any takes more than 5 s.
    #[test]
    #[ignore]
    fn sweep_of_the_match_list() {
        use egui_kittest::Harness;
        use std::time::{Duration, Instant};
        let folder = std::env::var("SAGE_GUI_RESULTS").expect("set SAGE_GUI_RESULTS");
        let mut viewer = Viewer::default();
        viewer.open(&folder);
        viewer.wait_until_open();
        let results = viewer.results.clone().unwrap();
        let shown = viewer.shown.clone();
        let mut picks: Vec<usize> = shown.iter().copied().take(100).collect();
        let step = (shown.len() / 400).max(1);
        picks.extend(shown.iter().copied().step_by(step).take(400));
        picks.extend(shown.iter().copied().filter(|&i| matches!(results.matches[i].kind, Kind::Multi | Kind::Loop)).take(150));
        let mut runs = HashSet::new();
        picks.extend(shown.iter().copied().filter(|&i| runs.insert(results.matches[i].file.clone())));
        let mut seen = HashSet::new();
        picks.retain(|i| seen.insert(*i));

        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1500.0, 1200.0)).build_ui_state(
            move |ui, v: &mut Viewer| {
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                egui::ScrollArea::vertical().show(ui, |ui| v.ui(ui, "", &mut crate::library::Library::default()));
            },
            viewer,
        );
        harness.run_steps(3);
        // SAGE_GUI_WAIT_RUNS: pick once every run is open (else right away,
        // while they are opened in the background)
        let t = Instant::now();
        while std::env::var("SAGE_GUI_WAIT_RUNS").is_ok() && t.elapsed().as_secs() < 120 {
            let (open, total) = harness.state().runs;
            if total > 0 && open == total {
                println!("all {total} runs open {:.2?} after the results", t.elapsed());
                break;
            }
            harness.step();
            std::thread::sleep(Duration::from_millis(10));
        }
        // (seconds, slowest frame, first of its run, kind, title)
        let mut times: Vec<(f64, f64, bool, Kind, String)> = Vec::new();
        let mut failed = Vec::new();
        for &i in &picks {
            let m = &results.matches[i];
            let first_of_run = !harness.state().spectra.keys().any(|(f, _)| f == &m.file);
            harness.state_mut().selected = Some(i);
            let t = Instant::now();
            let mut slowest = Duration::ZERO;
            while harness.state().annotated != Some((i, harness.state().model)) && t.elapsed().as_secs() < 30 {
                if harness.state().not_found.contains(&m.key()) {
                    break;
                }
                let f = Instant::now();
                harness.step();
                slowest = slowest.max(f.elapsed());
                std::thread::sleep(Duration::from_millis(1));
            }
            let s = t.elapsed().as_secs_f64();
            if harness.state().annotated != Some((i, harness.state().model)) || s > 5.0 {
                failed.push(format!("{} ({} scan {}): {s:.2} s", m.title(), m.file, m.scan));
            }
            times.push((s, slowest.as_secs_f64(), first_of_run, m.kind, format!("{} ({} scan {})", m.title(), m.file, m.scan)));
        }
        let summary = |name: &str, keep: &dyn Fn(&(f64, f64, bool, Kind, String)) -> bool| {
            let mut v: Vec<f64> = times.iter().filter(|t| keep(t)).map(|t| t.0 * 1000.0).collect();
            if v.is_empty() {
                return;
            }
            v.sort_by(f64::total_cmp);
            let at = |q: f64| v[((v.len() - 1) as f64 * q).round() as usize];
            println!(
                "{name:34} {:4} picks: median {:7.1} ms, 95% {:7.1} ms, max {:7.1} ms",
                v.len(),
                at(0.5),
                at(0.95),
                v[v.len() - 1]
            );
        };
        println!("{} matches shown, {} picked, {} runs", shown.len(), picks.len(), runs.len());
        summary("first match picked from a run", &|t| t.2);
        summary("run already open: all", &|t| !t.2);
        summary("run already open: linear", &|t| !t.2 && t.3 == Kind::Linear);
        summary("run already open: crosslink", &|t| !t.2 && t.3 == Kind::Crosslink);
        summary("run already open: loop-link", &|t| !t.2 && t.3 == Kind::Loop);
        summary("run already open: multivalent", &|t| !t.2 && t.3 == Kind::Multi);
        let mut slow = times.clone();
        slow.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!("slowest picks:");
        for (s, frame, first, _, title) in slow.iter().take(8) {
            println!("  {:7.1} ms (slowest frame {:6.1} ms){}  {title}", s * 1000.0, frame * 1000.0, if *first { ", first of its run" } else { "" });
        }
        assert!(failed.is_empty(), "not shown within 5 s: {failed:#?}");
    }

    /// The viewer picking each match whose title starts with one of
    /// `SAGE_GUI_TITLES` (`;`-separated), as a user would: time until its
    /// spectrum is read, and the time of each frame after (`SAGE_GUI_RESULTS`)
    #[test]
    #[ignore]
    fn picking_matches_timing() {
        use egui_kittest::Harness;
        use std::time::Instant;
        let folder = std::env::var("SAGE_GUI_RESULTS").expect("set SAGE_GUI_RESULTS");
        let titles = std::env::var("SAGE_GUI_TITLES").unwrap_or_default();
        let mut viewer = Viewer::default();
        viewer.open(&folder);
        viewer.wait_until_open();
        let results = viewer.results.clone().unwrap();
        let mut installed = false;
        let mut harness = Harness::builder().with_size(egui::vec2(1500.0, 1200.0)).build_ui_state(
            move |ui, v: &mut Viewer| {
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                egui::ScrollArea::vertical().show(ui, |ui| v.ui(ui, "", &mut crate::library::Library::default()));
            },
            viewer,
        );
        harness.run_steps(3);
        for wanted in titles.split(';').filter(|t| !t.is_empty()) {
            let Some(i) = harness.state().shown.iter().copied().find(|&i| results.matches[i].title().starts_with(wanted)) else {
                println!("not shown: {wanted}");
                continue;
            };
            let key = results.matches[i].key();
            harness.state_mut().selected = Some(i);
            let t = Instant::now();
            let mut frames = Vec::new();
            while harness.state().annotated != Some((i, harness.state().model)) && t.elapsed().as_secs() < 120 {
                let f = Instant::now();
                harness.step();
                frames.push(f.elapsed());
                std::thread::sleep(std::time::Duration::from_millis(2));
            }
            let shown = t.elapsed();
            let slowest = frames.iter().max().copied().unwrap_or_default();
            let mut after = Vec::new();
            for _ in 0..5 {
                let f = Instant::now();
                harness.step();
                after.push(f.elapsed().as_secs_f64() * 1000.0);
            }
            println!(
                "{wanted} ({} scan {}): annotated and shown after {shown:.2?} ({} frames, slowest {slowest:.2?}); \
                 frames after: {:?} ms",
                key.0,
                key.1,
                frames.len(),
                after.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>()
            );
        }
    }

    /// A results folder with three crosslinks, two with long titles
    fn long_titles() -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("sage-gui-divider-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("results.json"), r#"{"mzml_paths": ["a.d"]}"#).unwrap();
        let mut tsv = String::from(
            "filename\tscannr\trank\tlabel\tclass\tlink_type\tpeptide_a\tpeptide_b\tlink_a\tlink_b\t\
             proteins_a\tproteins_b\tcharge\thyperscore\tspectrum_q\tcrosslink_q\trt\n",
        );
        for (i, (a, b)) in [
            ("KVPSPTGEYVKEPEWVLETDGVNLSEVMTVPGIDPTR", "IQYAKDILQKEFLPHITQLEGFESR"),
            ("TVISGDPNLELDQVGVPKSIAKTLTYPEVVTPYNIDR", "SAGNIVQVFKKAAPSPISHVAEIR"),
            ("GLEKVSTAAMQR", "TDYHFPNEWKLIR"),
        ]
        .iter()
        .enumerate()
        {
            tsv.push_str(&format!(
                "a.d\t{i}\t1\t1\tTT\tcrosslink\t{a}\t{b}\t1\t5\tsp|P1|A\tsp|P2|B\t4\t{}\t0.001\t0.001\t30\n",
                100 - i
            ));
        }
        std::fs::write(dir.join("crosslinks.sage.tsv"), tsv).unwrap();
        dir
    }

    /// Drag the divider between the match list and the spectrum with the
    /// pointer, as a user would. `SAGE_GUI_FIGURES` saves before / after images.
    #[test]
    fn divider_drags_to_resize_the_list() {
        use egui_kittest::{kittest::Queryable, Harness};
        let dir = long_titles();
        let mut viewer = Viewer::default();
        viewer.open(&dir.display().to_string());
        viewer.wait_until_open();
        let mut installed = false;
        // 60 frames a second, so two clicks fall within egui's double-click time
        let mut harness = Harness::builder().with_size(egui::vec2(1400.0, 900.0)).with_step_dt(1.0 / 60.0).build_ui_state(
            move |ui, v: &mut Viewer| {
                // fonts take effect on the frame after they are set
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                v.ui(ui, "", &mut crate::library::Library::default());
            },
            viewer,
        );
        harness.run_steps(6);
        let save = |harness: &mut Harness<'_, Viewer>, name: &str| {
            if let Ok(out) = std::env::var("SAGE_GUI_FIGURES") {
                std::fs::create_dir_all(&out).unwrap();
                harness.render().unwrap().save(std::path::Path::new(&out).join(name)).unwrap();
            }
        };
        save(&mut harness, "viewer_divider_before.png");
        assert_eq!(harness.state().list_width, LIST_WIDTH);

        let drag = |harness: &mut Harness<'_, Viewer>, dx: f32| {
            let r = harness.get_by_label("Resize the match list").bounding_box().unwrap();
            let start = egui::pos2(((r.x0 + r.x1) / 2.0) as f32, ((r.y0 + r.y1) / 2.0) as f32);
            let button = |pressed| egui::Event::PointerButton {
                pos: if pressed { start } else { start + egui::vec2(dx, 0.0) },
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: Default::default(),
            };
            harness.input_mut().events.push(egui::Event::PointerMoved(start));
            harness.run_steps(6);
            harness.input_mut().events.push(button(true));
            harness.run_steps(6);
            for step in 1..=5 {
                harness.input_mut().events.push(egui::Event::PointerMoved(start + egui::vec2(dx * step as f32 / 5.0, 0.0)));
                harness.run_steps(6);
            }
            harness.input_mut().events.push(button(false));
            harness.run_steps(6);
        };
        // wider by the distance dragged
        drag(&mut harness, 250.0);
        let wide = harness.state().list_width;
        assert!((wide - (LIST_WIDTH + 250.0)).abs() < 2.0, "list width {wide}");
        save(&mut harness, "viewer_divider_after.png");
        // never so wide that the spectrum loses its room, never narrower than the minimum
        drag(&mut harness, 2000.0);
        assert!(harness.state().list_width <= 1400.0 - MIN_SPECTRUM_WIDTH, "{}", harness.state().list_width);
        drag(&mut harness, -3000.0);
        assert_eq!(harness.state().list_width, MIN_LIST_WIDTH);
        // double-click: back to the default width
        let r = harness.get_by_label("Resize the match list").bounding_box().unwrap();
        let at = egui::pos2(((r.x0 + r.x1) / 2.0) as f32, ((r.y0 + r.y1) / 2.0) as f32);
        harness.input_mut().events.push(egui::Event::PointerMoved(at));
        harness.run_steps(6);
        for _ in 0..2 {
            for pressed in [true, false] {
                harness.input_mut().events.push(egui::Event::PointerButton {
                    pos: at,
                    button: egui::PointerButton::Primary,
                    pressed,
                    modifiers: Default::default(),
                });
                harness.step();
            }
        }
        harness.run_steps(6);
        assert_eq!(harness.state().list_width, LIST_WIDTH);
        // rows stay one line: every match label is as tall as the shortest
        let heights: Vec<f64> = harness
            .get_all_by_role(egui::accesskit::Role::Button)
            .filter(|n| n.label().is_some_and(|l| l.starts_with("XL ")))
            .filter_map(|n| n.bounding_box())
            .map(|b| b.y1 - b.y0)
            .collect();
        assert_eq!(heights.len(), 3, "{heights:?}");
        assert!(heights.iter().all(|h| (h - heights[0]).abs() < 0.5), "{heights:?}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A results folder (`name`) of `n` crosslink matches, best first: by
    /// turns two crosslinks, a loop-link and a multivalent species
    fn every_kind(name: &str, n: usize) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("sage-gui-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("results.json"), r#"{"mzml_paths": ["a.d"]}"#).unwrap();
        let mut tsv = String::from(
            "filename\tscannr\trank\tlabel\tclass\tlink_type\tpeptide_a\tpeptide_b\tlink_a\tlink_b\t\
             proteins_a\tproteins_b\tcharge\thyperscore\tspectrum_q\tcrosslink_q\trt\ttopology\tspecies\n",
        );
        const AA: &[u8] = b"ACDEFGHILMNPQSTVWY";
        // a peptide of its own for each match
        let peptide = |i: usize, j: usize| format!("K{}{}{}R", AA[i / 18 % 18] as char, AA[i % 18] as char, AA[j] as char);
        for i in 0..n {
            let (a, b, c) = (peptide(i, 0), peptide(i, 1), peptide(i, 2));
            let (kind, partner, links, topology, species) = match i % 4 {
                2 => ("loop", String::new(), "1\t4", "", String::new()),
                3 => ("multivalent", b.clone(), "1\t1", "a1b1c", format!("[1] {a} [2] {b} [3] {c} | 1:K1-2:K1; 2:K1-3:K1")),
                _ => ("crosslink", b.clone(), "1\t1", "", String::new()),
            };
            tsv.push_str(&format!(
                "a.d\t{i}\t1\t1\tTT\t{kind}\t{a}\t{partner}\t{links}\tsp|P1|A\tsp|P2|B\t4\t{}\t0.001\t0.001\t30\t{topology}\t{species}\n",
                500 - i
            ));
        }
        std::fs::write(dir.join("crosslinks.sage.tsv"), tsv).unwrap();
        dir
    }

    /// A harness drawing the tab with the results in `dir`
    fn viewer_harness(dir: &std::path::Path) -> egui_kittest::Harness<'static, Viewer> {
        let mut viewer = Viewer::default();
        viewer.open(&dir.display().to_string());
        viewer.wait_until_open();
        let mut installed = false;
        let mut harness = egui_kittest::Harness::builder().with_size(egui::vec2(1400.0, 900.0)).build_ui_state(
            move |ui, v: &mut Viewer| {
                // fonts take effect on the frame after they are set
                if !installed {
                    crate::theme::install(ui.ctx(), false);
                    installed = true;
                    return;
                }
                v.ui(ui, "", &mut crate::library::Library::default());
            },
            viewer,
        );
        harness.run_steps(4);
        harness
    }

    /// The Up and Down arrow keys step through the list from the match
    /// picked, scrolling it into view; not while a text box has the keyboard
    #[test]
    fn arrow_keys_step_through_the_list() {
        use egui_kittest::{kittest::Queryable, Harness};
        let dir = every_kind("arrow-keys", 60);
        let mut harness = viewer_harness(&dir);
        let row = |h: &Harness<'_, Viewer>| {
            let v = h.state();
            v.selected.and_then(|s| v.shown.iter().position(|&i| i == s))
        };
        let press = |h: &mut Harness<'_, Viewer>, key: egui::Key, times: usize| {
            for _ in 0..times {
                h.press_key(key);
                h.run_steps(2);
            }
        };
        assert_eq!(harness.state().shown.len(), 60);
        assert_eq!(row(&harness), Some(0), "the best match is picked when the results open");
        press(&mut harness, egui::Key::ArrowDown, 3);
        assert_eq!(row(&harness), Some(3));
        press(&mut harness, egui::Key::ArrowUp, 1);
        assert_eq!(row(&harness), Some(2));
        press(&mut harness, egui::Key::ArrowUp, 5);
        assert_eq!(row(&harness), Some(0), "stops at the top");

        // the row picked is in view, whole, however far down it is
        let in_view = |h: &Harness<'_, Viewer>| {
            let v = h.state();
            let m = &v.results.as_ref().unwrap().matches[v.selected.unwrap()];
            let tag = match m.kind {
                Kind::Crosslink => "XL ",
                Kind::Loop => "loop ",
                Kind::Multi => "multi ",
                Kind::Linear => "",
            };
            let start = format!("{tag}{}", m.title());
            let node = h
                .get_all_by_role(egui::accesskit::Role::Button)
                .find(|n| n.label().is_some_and(|l| l.starts_with(&start)))
                .unwrap_or_else(|| panic!("no row {start} drawn"));
            let b = node.bounding_box().unwrap();
            let list = v.list_scroll.1;
            b.y0 as f32 >= list.top() - 0.5 && b.y1 as f32 <= list.bottom() + 0.5
        };
        assert!(in_view(&harness));
        for (key, times, expected) in
            [(egui::Key::ArrowDown, 45, 45), (egui::Key::ArrowDown, 100, 59), (egui::Key::ArrowUp, 30, 29), (egui::Key::ArrowUp, 40, 0)]
        {
            press(&mut harness, key, times);
            assert_eq!(row(&harness), Some(expected), "after {key:?} x{times}");
            assert!(in_view(&harness), "row {expected} is in view (scrolled to {})", harness.state().list_scroll.0);
        }
        assert_eq!(harness.state().list_scroll.0, 0.0, "back at the top");

        // a match picked that is filtered out: Down starts from the top
        harness.state_mut().selected = Some(3);
        harness.state_mut().show_multi = false;
        harness.run_steps(2);
        press(&mut harness, egui::Key::ArrowDown, 1);
        assert_eq!(harness.state().selected, Some(harness.state().shown[0]));

        // typing in a text box: the keys are the box's
        let search = harness.get_all_by_role(egui::accesskit::Role::TextInput).last().unwrap();
        search.focus();
        harness.run_steps(2);
        let picked = harness.state().selected;
        press(&mut harness, egui::Key::ArrowDown, 2);
        assert_eq!(harness.state().selected, picked, "not while typing");
        // Escape leaves the box, and the keys step through the list again
        press(&mut harness, egui::Key::Escape, 1);
        press(&mut harness, egui::Key::ArrowDown, 2);
        assert_eq!(row(&harness), Some(2));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Any combination of crosslinks, loop-links and multivalent species is
    /// listed, picked with the check boxes; a kind not in the results is
    /// greyed out
    #[test]
    fn kind_filters_show_any_combination() {
        use egui_kittest::kittest::Queryable;
        let dir = every_kind("kind-filters", 40);
        let mut harness = viewer_harness(&dir);
        let kinds = |v: &Viewer| {
            let matches = &v.results.as_ref().unwrap().matches;
            let mut n = [0; 4];
            v.shown.iter().for_each(|&i| n[matches[i].kind as usize] += 1);
            n
        };
        assert_eq!(kinds(harness.state()), [0, 20, 10, 10], "every kind at first");
        // as a user clicks the boxes
        harness.get_by_label("loop-links").click();
        harness.run_steps(2);
        assert_eq!(kinds(harness.state()), [0, 20, 0, 10]);
        if let Ok(out) = std::env::var("SAGE_GUI_FIGURES") {
            std::fs::create_dir_all(&out).unwrap();
            harness.render().unwrap().save(std::path::Path::new(&out).join("viewer_kind_filters.png")).unwrap();
        }
        harness.get_by_label("crosslinks").click();
        harness.run_steps(2);
        assert_eq!(kinds(harness.state()), [0, 0, 0, 10]);
        harness.get_by_label("multivalent").click();
        harness.run_steps(2);
        assert_eq!(kinds(harness.state()), [0, 0, 0, 0]);
        harness.get_by_label("loop-links").click();
        harness.run_steps(2);
        assert_eq!(kinds(harness.state()), [0, 0, 10, 0]);
        // every combination
        for mask in 0..8 {
            let v = harness.state_mut();
            (v.show_pairs, v.show_loops, v.show_multi) = (mask & 1 != 0, mask & 2 != 0, mask & 4 != 0);
            harness.run_steps(2);
            let on = |bit: usize, count: usize| if mask & bit != 0 { count } else { 0 };
            assert_eq!(kinds(harness.state()), [0, on(1, 20), on(2, 10), on(4, 10)], "mask {mask}");
        }
        // no linear matches in these results
        assert!(harness.get_by_label("linear").is_disabled());
        assert!(!harness.get_by_label("multivalent").is_disabled());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn rows_scroll_into_view() {
        // rows 30 apart, 24 tall; 300 in view
        assert_eq!(scroll_into_view(2, 30.0, 24.0, (0.0, 300.0)), None);
        assert_eq!(scroll_into_view(9, 30.0, 24.0, (0.0, 300.0)), None, "the last whole row");
        assert_eq!(scroll_into_view(10, 30.0, 24.0, (0.0, 300.0)), Some(24.0), "just enough to show it");
        assert_eq!(scroll_into_view(3, 30.0, 24.0, (120.0, 300.0)), Some(90.0), "above: at the top");
        assert_eq!(scroll_into_view(4, 30.0, 24.0, (120.0, 300.0)), None);
    }

    /// Draw the map of `a` headlessly with `hl`: its shapes, and where its glyphs are
    fn draw_map(a: &Annotation, hl: &Highlight) -> (Vec<egui::epaint::ClippedShape>, Vec<(Vec<egui::Pos2>, Glyph)>) {
        let ctx = egui::Context::default();
        let mut hits = Vec::new();
        let output = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| hits = coverage_view(ui, a, &[], hl).2);
        });
        (output.shapes, hits)
    }

    /// Every glyph of the map stands for peaks, and every ion with a glyph
    /// has it drawn (to point at): a crosslink and a multivalent species
    #[test]
    fn every_glyph_has_its_peaks_and_every_ion_its_glyph() {
        for (name, (_, a)) in [("crosslink", model::test::cleaved_dsso()), ("species", model::test::cleaved_multi())] {
            let ions = highlight::ions(&a);
            let (_, hits) = draw_map(&a, &Highlight::default());
            let drawn: HashSet<Glyph> = hits.iter().map(|(_, g)| *g).collect();
            for g in &drawn {
                assert!(!Highlight::of(&ions, Focus::Glyph(*g)).peaks.is_empty(), "{name}: {g:?} has no peaks");
            }
            for ion in &ions {
                if let Some(g) = ion.glyph {
                    assert!(drawn.contains(&g), "{name}: {} ({g:?}) is not drawn", ion.text);
                }
            }
            assert!(drawn.iter().any(|g| matches!(g, Glyph::Stub { .. })) && drawn.iter().any(|g| matches!(g, Glyph::StubHook { .. })));
            if name == "species" {
                assert!(drawn.iter().any(|g| matches!(g, Glyph::Stubs { .. })) && drawn.iter().any(|g| matches!(g, Glyph::Stub { link: Some(_), .. })));
            }
        }
    }

    /// A triangle picked out: ringed, the other glyphs faded; the pointer on
    /// it (or its name) finds it
    #[test]
    fn picked_glyphs_stand_out_and_others_fade() {
        let (_, a) = model::test::cleaved_dsso();
        let ions = highlight::ions(&a);
        let glyph = Glyph::Stub { peptide: 0, stub: 0, link: None };
        let triangles = |shapes: &[egui::epaint::ClippedShape]| -> Vec<Color32> {
            shapes
                .iter()
                .filter_map(|c| match &c.shape {
                    egui::Shape::Path(path) if path.closed && path.points.len() == 3 => Some(path.fill),
                    _ => None,
                })
                .collect()
        };
        let rings = |shapes: &[egui::epaint::ClippedShape]| shapes.iter().filter(|c| matches!(c.shape, egui::Shape::Circle(_))).count();
        let (plain, hits) = draw_map(&a, &Highlight::default());
        assert_eq!(triangles(&plain).iter().filter(|c| **c == stub_color(0)).count(), 2, "P+A on both peptides");
        assert_eq!(rings(&plain), 0);
        let (shapes, _) = draw_map(&a, &Highlight::of(&ions, Focus::Glyph(glyph)));
        let colors = triangles(&shapes);
        assert_eq!(colors.iter().filter(|c| **c == stub_color(0)).count(), 1, "the one picked keeps its colour");
        assert_eq!(colors.iter().filter(|c| **c == stub_color(0).gamma_multiply(0.3)).count(), 1, "the other faded");
        assert_eq!(rings(&shapes), 1);
        // the pointer on the triangle or a little right of it, on its name
        let (points, _) = hits.iter().find(|(_, g)| *g == glyph).unwrap();
        assert_eq!(glyph_at(&hits, points[0]), Some(glyph));
        assert_eq!(glyph_at(&hits, points[0] + egui::vec2(9.0, 2.0)), Some(glyph));
        assert_eq!(glyph_at(&hits, points[0] + egui::vec2(0.0, 30.0)), None, "nothing there");
    }

    #[test]
    fn picked_labels_stack_where_they_would_overlap() {
        // 60 points wide on peaks of one height: the second overlaps the
        // first, the fourth both; one far right, one on a taller peak
        let labels = [(100.0, 60.0, 300.0), (130.0, 60.0, 300.0), (400.0, 60.0, 300.0), (160.0, 60.0, 300.0), (100.0, 60.0, 100.0)];
        assert_eq!(label_levels(&labels, 17.0), vec![0, 1, 0, 2, 0]);
        assert!(label_levels(&[], 17.0).is_empty());
    }
}
