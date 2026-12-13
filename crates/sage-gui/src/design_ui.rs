//! The Design tab (sage-gui): the experiment design of the Files tab's runs
//! (each run's type, condition, replicates, fraction, batch and plex) in a
//! table made for hundreds of runs (drag, Shift and Ctrl to select; batch
//! edits; undo, redo and reset; tokens of file names and regular
//! expressions; replicates numbered as runs join a condition; sample sheets
//! in and out), and with isobaric labels each plex's channels in rainbow
//! colours, their roles (sample, bridge, empty), checks that the
//! normalization still holds, and a planner for a balanced layout.

use super::*;
use crate::design::{self, file_name, type_label, Design, Field, RunType, Sheet, SheetKind, Splitter, Target};
use crate::isobaric::{ChannelAnnotation, ChannelRole, NormChoice, PlexAnnotation};
use egui::text::{LayoutJob, TextWrapping};
use egui::{pos2, vec2, Align2, FontId, Rect, Sense, TextFormat};
use sage_core::tmt_integrator::{Normalization, Reference};
use std::collections::{BTreeMap, BTreeSet};

/// What undo and redo restore: the runs' design and the plexes' channels
type Snapshot = (Design, Vec<PlexAnnotation>);

/// Height of a run's row
const ROW: f32 = 22.0;
/// Height of a channel's row in the plex grid
const CELL: f32 = 24.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Column {
    Run,
    Type,
    Condition,
    BioRep,
    TechRep,
    Fraction,
    Batch,
    Plex,
    Labels,
}

impl Column {
    fn label(self) -> &'static str {
        match self {
            Column::Run => "Run",
            Column::Type => "Type",
            Column::Condition => "Condition",
            Column::BioRep => "Bio rep",
            Column::TechRep => "Tech rep",
            Column::Fraction => "Fraction",
            Column::Batch => "Batch",
            Column::Plex => "Plex",
            Column::Labels => "Labels",
        }
    }

    fn field(self) -> Option<Field> {
        match self {
            Column::Run => None,
            Column::Type => Some(Field::Type),
            Column::Condition => Some(Field::Condition),
            Column::BioRep => Some(Field::BioRep),
            Column::TechRep => Some(Field::TechRep),
            Column::Fraction => Some(Field::Fraction),
            Column::Batch => Some(Field::Batch),
            Column::Plex => Some(Field::Plex),
            Column::Labels => None,
        }
    }

    fn width(self) -> f32 {
        match self {
            Column::Run => 0.0,
            Column::Type => 112.0,
            Column::Condition => 150.0,
            Column::BioRep | Column::TechRep | Column::Fraction => 68.0,
            Column::Batch => 100.0,
            Column::Plex => 110.0,
            Column::Labels => 190.0,
        }
    }

    fn tip(self) -> &'static str {
        match self {
            Column::Run => "The run's file. Click to select, drag over runs to select a range, Shift+click to extend, \
                Ctrl+click to add or remove one. Click a header to sort.",
            Column::Type => "What the run is for: a sample (crosslinked, in a crosslink search); a linear control, \
                searched for linear peptides only (no crosslinker); identify only (a library or QC run: searched, not \
                quantified); excluded (not searched). Right-click a run to change it.",
            Column::Condition => "The sample group. Runs given a condition get its next replicate number. \
                Double-click to type one.",
            Column::BioRep => "The biological replicate: the sample within its condition. Runs of one condition, \
                replicate and technical replicate are one sample's fractions, summed.",
            Column::TechRep => "The technical replicate (injection): a column of its own in the tables, one \
                biological replicate for MSstats.",
            Column::Fraction => "The fraction. A run whose fraction follows the previous run's joins its sample \
                when a condition is set.",
            Column::Batch => "The batch (acquisition day, column, ...), for the statistics.",
            Column::Plex => "The isobaric plex: the runs (fractions) of one plex share it.",
            Column::Labels => "MS1 labelling: the condition each label carries in the run (L light, M medium, H heavy), so \
                that ratios keep one direction when a replicate has the labels the other way round. Set them in Labels, \
                below the table.",
        }
    }
}

fn columns(isobaric: bool, labelled: bool) -> Vec<Column> {
    if isobaric {
        vec![Column::Run, Column::Type, Column::Plex, Column::Fraction, Column::TechRep, Column::Batch]
    } else if labelled {
        vec![Column::Run, Column::Type, Column::Condition, Column::BioRep, Column::Labels, Column::TechRep, Column::Fraction, Column::Batch]
    } else {
        vec![Column::Run, Column::Type, Column::Condition, Column::BioRep, Column::TechRep, Column::Fraction, Column::Batch]
    }
}

/// MS1 labelling: the labels a run's conditions can sit on (SILAC or
/// dimethyl channels, else an isotope-labelled linker's light and heavy
/// forms), as sage.exe's label tables name them; empty without, and with
/// isobaric labels (hyperplexing has the plex grid's lanes)
pub(crate) fn label_names(s: &Settings) -> Vec<String> {
    if s.tmt != Tmt::None {
        return Vec::new();
    }
    if s.labels.enabled {
        return s.labels.core().map(|c| c.names()).unwrap_or_default();
    }
    if s.crosslink.enabled && s.crosslink.heavy_linker {
        return vec!["light".into(), "heavy".into()];
    }
    Vec::new()
}

/// A label's letter in the runs' table (`L`, `M`, `H`)
fn label_letter(label: &str) -> String {
    label.chars().next().map(|c| c.to_uppercase().collect()).unwrap_or_default()
}

/// What sage.exe will make of the runs' labels: the samples' label
/// conditions, as its label tables take them (the label-free design)
fn label_conditions_of(s: &Settings, files: &[String], names: &[String]) -> Option<(sage_core::ms1quant::proteins::Design, sage_core::ms1quant::proteins::LabelConditions)> {
    use sage_core::ms1quant::proteins::{design, label_conditions, RunDesign};
    let rows: Vec<RunDesign> = serde_json::from_value(serde_json::Value::Array(s.design.to_json(files, false))).ok()?;
    let d = design(files, &rows);
    let lc = label_conditions(&d, files, &rows, names, &s.reference_condition)?;
    Some((d, lc))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Level {
    Ok,
    Info,
    Warn,
    Bad,
}

fn level_color(ui: &Ui, level: Level) -> Color32 {
    let c = theme::status_of(ui);
    match level {
        Level::Ok => c.ok,
        Level::Info => theme::muted(ui),
        Level::Warn => c.warn,
        Level::Bad => c.bad,
    }
}

/// The Design tab's own state (not the settings)
pub struct DesignUi {
    /// The selected runs' file names
    selected: BTreeSet<String>,
    /// Shift+click's start, in the rows as shown
    anchor: Option<usize>,
    /// A drag's first row, and the selection before it (Ctrl+drag adds)
    drag_from: Option<usize>,
    drag_base: BTreeSet<String>,
    sort: Option<(Column, bool)>,
    filter: String,
    unassigned_only: bool,
    /// A cell typed in: the run and its column
    editing: Option<(String, Column)>,
    edit_text: String,
    edit_focus: bool,
    condition: String,
    batch: String,
    plex: String,
    bio_rep: u32,
    run_type: RunType,
    splitter: Splitter,
    /// The picked token positions
    picked: Vec<usize>,
    target: Field,
    joiner: String,
    suggestions: Option<Result<Vec<design::Suggestion>, (usize, usize)>>,
    regex: String,
    regex_cache: Option<(String, Result<regex::Regex, String>)>,
    /// A sample sheet being imported, and its file's name
    sheet: Option<(Sheet, Option<String>)>,
    values_field: Field,
    /// Text pasted for a sample sheet
    paste: Option<String>,
    message: Option<(String, Level)>,
    undoer: egui::util::undoer::Undoer<Snapshot>,
    reset_armed: bool,
    renames: BTreeMap<String, String>,
    // the plex grid
    cells: BTreeSet<(usize, usize)>,
    cell_anchor: Option<(usize, usize)>,
    cell_drag: bool,
    cell_base: BTreeSet<(usize, usize)>,
    cell_condition: String,
    cell_sample: String,
    annotation_plex: usize,
    planner_open: bool,
    plan_rows: Vec<(String, u32)>,
    plan_bridge_on: bool,
    plan_bridge: Option<usize>,
    plan_reserved: String,
    plan_prefix: String,
    plan_reference: bool,
    /// Hyperplexing: a sample per SILAC label (a lane of each plex per label)
    lanes: bool,
    /// MS1 labelling: the conditions typed for each label
    label_text: Vec<String>,
}

impl Default for DesignUi {
    fn default() -> Self {
        Self {
            selected: BTreeSet::new(),
            anchor: None,
            drag_from: None,
            drag_base: BTreeSet::new(),
            sort: None,
            filter: String::new(),
            unassigned_only: false,
            editing: None,
            edit_text: String::new(),
            edit_focus: false,
            condition: String::new(),
            batch: String::new(),
            plex: String::new(),
            bio_rep: 1,
            run_type: RunType::Sample,
            splitter: Splitter::default(),
            picked: Vec::new(),
            target: Field::Condition,
            joiner: "-".into(),
            suggestions: None,
            regex: String::new(),
            regex_cache: None,
            sheet: None,
            values_field: Field::Condition,
            paste: None,
            message: None,
            undoer: egui::util::undoer::Undoer::with_settings(egui::util::undoer::Settings {
                max_undos: 200,
                stable_time: 0.4,
                auto_save_interval: 30.0,
            }),
            reset_armed: false,
            renames: BTreeMap::new(),
            cells: BTreeSet::new(),
            cell_anchor: None,
            cell_drag: false,
            cell_base: BTreeSet::new(),
            cell_condition: String::new(),
            cell_sample: String::new(),
            annotation_plex: 0,
            planner_open: false,
            plan_rows: vec![("Control".into(), 4), ("Treated".into(), 4)],
            plan_bridge_on: true,
            plan_bridge: None,
            plan_reserved: String::new(),
            plan_prefix: "P".into(),
            plan_reference: true,
            lanes: false,
            label_text: Vec::new(),
        }
    }
}

#[cfg(test)]
impl DesignUi {
    /// The guide's pictures: these runs selected, these token positions
    /// picked with these delimiters, these channel cells selected
    pub(crate) fn demo(selected: &[String], picked: Vec<usize>, delimiters: &str, cells: &[(usize, usize)]) -> Self {
        let mut st = Self::default();
        st.selected = selected.iter().cloned().collect();
        st.picked = picked;
        st.splitter.delimiters = delimiters.into();
        st.cells = cells.iter().copied().collect();
        st.condition = "KO-A".into();
        st
    }

    /// The guide's labels picture: these conditions typed for the labels
    pub(crate) fn with_label_text(mut self, text: &[&str]) -> Self {
        self.label_text = text.iter().map(|t| t.to_string()).collect();
        self
    }
}

fn snapshot(s: &Settings) -> Snapshot {
    (s.design.clone(), s.iso.plexes.clone())
}

fn restore(s: &mut Settings, snap: &Snapshot) {
    s.design = snap.0.clone();
    s.iso.plexes = snap.1.clone();
}

impl DesignUi {
    /// An undo point at the state before an action
    fn checkpoint(&mut self, s: &Settings) {
        self.undoer.add_undo(&snapshot(s));
    }

    fn undo(&mut self, s: &mut Settings) {
        if let Some(prev) = self.undoer.undo(&snapshot(s)).cloned() {
            restore(s, &prev);
            self.say("Undone", Level::Info);
        }
    }

    fn redo(&mut self, s: &mut Settings) {
        if let Some(next) = self.undoer.redo(&snapshot(s)).cloned() {
            restore(s, &next);
            self.say("Redone", Level::Info);
        }
    }

    fn say(&mut self, text: impl Into<String>, level: Level) {
        self.message = Some((text.into(), level));
    }

    /// The selected runs' file names: in the order shown, then any selected
    /// run the filter hides
    fn targets(&self, paths: &[String], order: &[usize]) -> Vec<String> {
        let mut out: Vec<String> =
            order.iter().map(|&i| file_name(&paths[i]).to_string()).filter(|n| self.selected.contains(n)).collect();
        for p in paths {
            let n = file_name(p).to_string();
            if self.selected.contains(&n) && !out.contains(&n) {
                out.push(n);
            }
        }
        out
    }

    /// The runs an action takes: the selected ones, else every run shown
    fn targets_or_shown(&self, paths: &[String], order: &[usize]) -> Vec<String> {
        let t = self.targets(paths, order);
        if t.is_empty() {
            order.iter().map(|&i| file_name(&paths[i]).to_string()).collect()
        } else {
            t
        }
    }
}

/// The colour of a condition (its place among the conditions)
fn condition_color(i: usize) -> Color32 {
    const HUES: [f32; 10] = [0.58, 0.08, 0.45, 0.76, 0.30, 0.92, 0.14, 0.52, 0.0, 0.67];
    egui::ecolor::Hsva::new(HUES[i % HUES.len()], 0.62, 0.88, 1.0).into()
}

/// A channel's colour: the rainbow from red (the first channel) to violet
/// (the last), as the kits' vial labels
pub(crate) fn channel_color(i: usize, n: usize) -> Color32 {
    let h = if n <= 1 { 0.0 } else { 0.80 * i as f32 / (n - 1) as f32 };
    egui::ecolor::Hsva::new(h, 0.70, 0.92, 1.0).into()
}

fn tint(c: Color32, alpha: u8) -> Color32 {
    Color32::from_rgba_unmultiplied(c.r(), c.g(), c.b(), alpha)
}

/// The Quantification tab's line about the design, and its button; true
/// when the Design tab should open
pub(crate) fn summary_row(ui: &mut Ui, s: &Settings) -> bool {
    let mut open = false;
    grid(ui, "quant_design_summary", |ui| {
        row(
            ui,
            "Experiment design",
            "Each run's condition, biological and technical replicate, fraction, batch, plex and type: on the Design tab. \
             Runs with the same condition, replicate and technical replicate are one sample's fractions, summed; \
             technical replicates are columns of their own; runs only identified, or excluded, are no sample's. \
             Without a design, each run is a sample of its own. experiment_annotation.tsv and design.tsv list them.",
            |ui| {
                ui.label(summary(s));
                let r = ui.button("Open the Design tab");
                open = r.clicked();
                r
            },
        );
    });
    open
}

/// One line about the design: runs, conditions, plexes, types
pub(crate) fn summary(s: &Settings) -> String {
    let files: Vec<String> = s.spectra.iter().map(|p| file_name(p).to_string()).collect();
    if files.is_empty() {
        return "no runs yet (Files tab)".into();
    }
    let isobaric = s.tmt != Tmt::None;
    let mut parts = vec![format!("{} run(s)", files.len())];
    let conditions = s.design.conditions(&files);
    let plexes = s.design.plexes(&files);
    if isobaric {
        parts.push(match plexes.len() {
            0 => "one plex".to_string(),
            n => format!("{n} plex(es)"),
        });
        let labels = hyperplex_labels(s);
        if !labels.is_empty() {
            parts.push(format!(
                "hyperplexed: {} SILAC labels{}",
                labels.len(),
                if s.iso.has_lanes() { ", a sample per label" } else { "" }
            ));
        }
    } else if conditions.is_empty() {
        parts.push("no conditions: each run a sample of its own".into());
    } else {
        parts.push(format!("{} condition(s)", conditions.len()));
    }
    for t in [RunType::Linear, RunType::Identify, RunType::Exclude] {
        let n = files.iter().filter(|f| s.design.get(f).run_type == t).count();
        if n > 0 {
            parts.push(format!("{n} {}", type_label(t, s.crosslink.enabled)));
        }
    }
    parts.join(", ")
}

/// The regular expression's help, with examples
const REGEX_TIP: &str = "Matched against each file name without its extension. Named groups (?<name>...) fill fields: \
    condition, rep (bio rep), tech, fraction, batch (or date), plex, type.\n\
    Building blocks: \\d a digit, \\d+ one or more digits, \\d{8} exactly eight, [^_]+ everything up to the next _, \
    .* anything, ^ and $ the name's start and end.\n\
    Examples:\n\
    • 20261212_timsTOF_KO-A_4584409: ^(?<date>\\d{8})_[^_]+_(?<condition>[^_]+)_\\d+$\n\
    • HeLa_Ctrl_R2_F07: _(?<condition>[^_]+)_R(?<rep>\\d+)_F(?<fraction>\\d+)$\n\
    • KO_2_inj3: ^(?<condition>[^_]+)_(?<rep>\\d+)_inj(?<tech>\\d+)$\n\
    • Plex3_F05: ^Plex(?<plex>\\d+)_F(?<fraction>\\d+)\n\
    The preview shows what the first runs give, and how many runs match.";

/// The rows of the runs as shown: filtered and sorted
fn shown(s: &Settings, st: &DesignUi, paths: &[String], isobaric: bool, crosslinking: bool) -> Vec<usize> {
    let needle = st.filter.trim().to_lowercase();
    let mut out: Vec<usize> = (0..paths.len())
        .filter(|&i| {
            let name = file_name(&paths[i]);
            let r = s.design.get(name);
            if st.unassigned_only {
                let assigned = if isobaric { !r.plex.is_empty() } else { !r.condition.is_empty() };
                if assigned || r.run_type != RunType::Sample {
                    return false;
                }
            }
            needle.is_empty()
                || [name.to_lowercase(), r.condition.to_lowercase(), r.batch.to_lowercase(), r.plex.to_lowercase()]
                    .iter()
                    .any(|x| x.contains(&needle))
                || r.labels.values().any(|c| c.to_lowercase().contains(&needle))
                || type_label(r.run_type, crosslinking).contains(&needle)
        })
        .collect();
    if let Some((c, ascending)) = st.sort {
        let key = |i: usize| -> (Option<u32>, String) {
            let name = file_name(&paths[i]);
            let r = s.design.get(name);
            match c {
                Column::Run => (None, name.to_lowercase()),
                Column::Type => (None, type_label(r.run_type, crosslinking).to_string()),
                Column::Condition => (None, r.condition.to_lowercase()),
                Column::BioRep => (r.bio_rep, String::new()),
                Column::TechRep => (r.tech_rep, String::new()),
                Column::Fraction => (r.fraction, String::new()),
                Column::Batch => (None, r.batch.to_lowercase()),
                Column::Plex => (None, r.plex.to_lowercase()),
                Column::Labels => (None, r.labels.iter().map(|(l, c)| format!("{l} {c}")).collect::<Vec<_>>().join(" ").to_lowercase()),
            }
        };
        out.sort_by(|&a, &b| {
            let (ka, kb) = (key(a), key(b));
            // numbers: unset last
            let o = match (ka.0, kb.0) {
                (Some(x), Some(y)) => x.cmp(&y),
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, Some(_)) => std::cmp::Ordering::Greater,
                (None, None) => ka.1.cmp(&kb.1),
            };
            if ascending {
                o
            } else {
                o.reverse()
            }
        });
    }
    out
}

/// The Design tab
pub(crate) fn design_tab(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi) {
    let paths: Vec<String> = s.spectra.clone();
    let isobaric = s.tmt != Tmt::None;
    let crosslinking = s.crosslink.enabled;
    // every change of the design or the plexes' channels can be undone
    let now = ui.input(|i| i.time);
    st.undoer.feed_state(now, &snapshot(s));
    let order = shown(s, st, &paths, isobaric, crosslinking);
    shortcuts(ui, s, st, &paths, &order, isobaric);

    heading(ui, "Experiment design");
    note(
        ui,
        "Optional: without a design each run is a sample of its own and every search works. Give runs conditions and \
         replicates for the tables' sample columns, experiment_annotation.tsv, MSstats and design.tsv (the results' \
         statistics). Select runs (drag, Shift, Ctrl, Ctrl+A), then set a field, pick a token of their file names, or \
         use a regular expression. Ctrl+Z undoes, Ctrl+Y redoes.",
    );
    ui.horizontal_wrapped(|ui| {
        let mode: Vec<String> = [
            (s.lfq, "label-free".to_string()),
            (s.labels.enabled, "MS1 labels".to_string()),
            (isobaric, format!("isobaric: {}", s.tmt.label())),
            (crosslinking, "crosslinking".to_string()),
            (s.crosslink.enabled && s.crosslink.heavy_linker, "isotope-labelled linker".to_string()),
        ]
        .into_iter()
        .filter(|(on, _)| *on)
        .map(|(_, t)| t)
        .collect();
        ui.label(RichText::new(summary(s)).strong());
        if !mode.is_empty() {
            ui.label(RichText::new(format!("({})", mode.join(", "))).color(theme::muted(ui)));
        }
    });
    toolbar(ui, s, st, &paths, isobaric);
    if let Some((text, level)) = &st.message {
        ui.label(RichText::new(text).color(level_color(ui, *level)));
    }
    if paths.is_empty() {
        note(ui, "Add spectrum files on the Files tab: their runs are listed here.");
    } else {
        duplicate_names(ui, &paths);
        if st.paste.is_some() || st.sheet.is_some() {
            sheet_panel(ui, s, st, &paths, &order, isobaric);
        }
        selection_bar(ui, st, &paths, &order);
        edit_bar(ui, s, st, &paths, &order, isobaric, crosslinking);
        parse_panel(ui, s, st, &paths, &order, isobaric);
        runs_table(ui, s, st, &paths, &order, isobaric, crosslinking);
        if !isobaric {
            conditions_panel(ui, s, st, &paths, &order);
            labels_panel(ui, s, st, &paths, &order);
        }
    }
    if isobaric {
        plex_section(ui, s, st, &paths);
    }
}

/// Undo, redo, select all, copy and paste, when no text is being typed
fn shortcuts(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], isobaric: bool) {
    if ui.ctx().memory(|m| m.focused().is_some()) {
        return;
    }
    use egui::{Key, Modifiers};
    let redo = ui.input_mut(|i| i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::Z) || i.consume_key(Modifiers::COMMAND, Key::Y));
    if redo {
        st.redo(s);
    } else if ui.input_mut(|i| i.consume_key(Modifiers::COMMAND, Key::Z)) {
        st.undo(s);
    }
    if ui.input_mut(|i| i.consume_key(Modifiers::COMMAND, Key::A)) {
        st.selected = order.iter().map(|&i| file_name(&paths[i]).to_string()).collect();
    }
    if ui.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Escape)) {
        st.selected.clear();
        st.cells.clear();
        st.editing = None;
    }
    let (copy, pasted) = ui.input(|i| {
        let copy = i.events.iter().any(|e| matches!(e, egui::Event::Copy));
        let pasted = i.events.iter().find_map(|e| match e {
            egui::Event::Paste(t) => Some(t.clone()),
            _ => None,
        });
        (copy, pasted)
    });
    if copy {
        let wanted: Vec<String> = paths.iter().filter(|p| st.selected.is_empty() || st.selected.contains(file_name(p))).cloned().collect();
        ui.ctx().copy_text(table_text(s, &wanted, isobaric));
        st.say(format!("{} run(s) copied as a table", wanted.len()), Level::Info);
    }
    if let Some(text) = pasted {
        read_sheet(st, &text, None);
    }
}

/// The design as XNova's design table
fn table_text(s: &Settings, paths: &[String], isobaric: bool) -> String {
    let channels = s.tmt.channels(&s.iso.reporter_mz);
    let labels = hyperplex_labels(s);
    design::design_tsv(&s.design, paths, isobaric.then_some((channels.as_slice(), &s.iso, labels.as_slice())))
}

fn read_sheet(st: &mut DesignUi, text: &str, file: Option<String>) {
    match design::parse_sheet(text, file.as_deref()) {
        Ok(sheet) => {
            st.sheet = Some((sheet, file));
            st.paste = None;
        }
        Err(e) => st.say(format!("The sheet could not be read: {e}"), Level::Bad),
    }
}

/// Undo, redo, reset; import and export
fn toolbar(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], isobaric: bool) {
    ui.horizontal_wrapped(|ui| {
        let current = snapshot(s);
        if ui.add_enabled(st.undoer.has_undo(&current), egui::Button::new("Undo")).on_hover_text("Ctrl+Z").clicked() {
            st.undo(s);
        }
        if ui.add_enabled(st.undoer.has_redo(&current), egui::Button::new("Redo")).on_hover_text("Ctrl+Y or Ctrl+Shift+Z").clicked() {
            st.redo(s);
        }
        let reset = if st.reset_armed { "Reset: click again" } else { "Reset" };
        let r = ui
            .add(egui::Button::new(reset))
            .on_hover_text("Forget the whole design: every run's fields and the plexes' channels (Undo brings it back)");
        if r.clicked() {
            if st.reset_armed {
                st.checkpoint(s);
                s.design = Design::default();
                s.iso.plexes.clear();
                st.selected.clear();
                st.cells.clear();
                st.reset_armed = false;
                st.say("Design reset: each run is a sample of its own again", Level::Info);
            } else {
                st.reset_armed = true;
            }
        }
        if r.lost_focus() || (!r.hovered() && st.reset_armed && ui.input(|i| i.pointer.any_click())) {
            st.reset_armed = false;
        }
        ui.separator();
        if ui
            .button("Import…")
            .on_hover_text(
                "A sample sheet: CSV or TSV with a header row, a column naming each run's file and any of condition, \
                 replicate, tech rep, fraction, batch, plex, type, channel and sample. For example:\n\
                 File,Condition,Replicate,Fraction\n\
                 HeLa_Ctrl_R1_F01.raw,Control,1,1\n\
                 HeLa_Ctrl_R1_F02.raw,Control,1,2\n\
                 HeLa_KO_R1_F01.raw,KO,1,1\n\
                 Also a FragPipe manifest (.fp-manifest), or an MSstats or MSstatsTMT annotation. You choose what each \
                 column is before it is applied; rows find their runs by file name, with or without its extension.",
            )
            .clicked()
        {
            if let Some(path) = rfd::FileDialog::new()
                .add_filter("Sample sheets", &["tsv", "csv", "txt", "fp-manifest"])
                .add_filter("All files", &["*"])
                .pick_file()
            {
                match std::fs::read_to_string(&path) {
                    Ok(text) => {
                        let name = path.file_name().map(|n| n.to_string_lossy().into_owned());
                        read_sheet(st, &text, name);
                    }
                    Err(e) => st.say(format!("{}: {e}", path.display()), Level::Bad),
                }
            }
        }
        if ui
            .button("Paste a sheet…")
            .on_hover_text("Paste rows copied from a spreadsheet (Ctrl+V with no field selected does it at once)")
            .clicked()
        {
            st.paste = Some(String::new());
            st.sheet = None;
        }
        ui.menu_button("Export", |ui| {
            let channels = s.tmt.channels(&s.iso.reporter_mz);
            let save = |st: &mut DesignUi, name: &str, text: String| {
                if let Some(path) = rfd::FileDialog::new().set_file_name(name).save_file() {
                    match std::fs::write(&path, text) {
                        Ok(()) => st.say(format!("Written: {}", path.display()), Level::Ok),
                        Err(e) => st.say(format!("{}: {e}", path.display()), Level::Bad),
                    }
                }
            };
            if ui.button("Design table (design.tsv)…").clicked() {
                save(st, "design.tsv", table_text(s, paths, isobaric));
                ui.close_menu();
            }
            if ui.button("FragPipe manifest (.fp-manifest)…").clicked() {
                save(st, "xnova.fp-manifest", design::fragpipe_manifest(&s.design, paths, isobaric));
                ui.close_menu();
            }
            if isobaric {
                if ui.button("MSstatsTMT annotation…").clicked() {
                    save(st, "msstatstmt_annotation.csv", design::msstats_tmt_annotation(&s.design, paths, &channels, &s.iso, &hyperplex_labels(s)));
                    ui.close_menu();
                }
            } else if ui.button("MSstats annotation…").clicked() {
                save(st, "msstats_annotation.csv", design::msstats_annotation(&s.design, paths));
                ui.close_menu();
            }
            if ui.button("Copy the table").clicked() {
                ui.ctx().copy_text(table_text(s, paths, isobaric));
                st.say("The design table is on the clipboard", Level::Info);
                ui.close_menu();
            }
        });
    });
}

/// Two runs with one file name: their results would be mixed up
fn duplicate_names(ui: &mut Ui, paths: &[String]) {
    let mut seen = BTreeSet::new();
    let doubles: BTreeSet<&str> = paths.iter().map(|p| file_name(p)).filter(|n| !seen.insert(*n)).collect();
    if !doubles.is_empty() {
        let names: Vec<&str> = doubles.into_iter().take(4).collect();
        ui.label(
            RichText::new(format!(
                "Runs share a file name ({}): results name runs by file name, so rename one of each pair.",
                names.join(", ")
            ))
            .color(theme::status_of(ui).bad),
        );
    }
}

/// A pasted or imported sheet: what each column is, and Import
fn sheet_panel(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], isobaric: bool) {
    egui::Frame::group(ui.style()).show(ui, |ui| {
        if let Some(text) = st.paste.as_mut() {
            ui.label(theme::bold("Paste a sample sheet"));
            ui.add(
                TextEdit::multiline(text)
                    .hint_text("Ctrl+V here: a header row (e.g. File, Condition, Replicate), then a row per run; or one column of values for the selected runs")
                    .desired_rows(5)
                    .desired_width(f32::INFINITY)
                    .font(egui::TextStyle::Monospace),
            );
            ui.horizontal(|ui| {
                let text = st.paste.clone().unwrap_or_default();
                if ui.add_enabled(!text.trim().is_empty(), egui::Button::new("Read")).clicked() {
                    read_sheet(st, &text, None);
                }
                if ui.button("Cancel").clicked() {
                    st.paste = None;
                }
            });
            return;
        }
        let Some((sheet, file)) = st.sheet.as_mut() else { return };
        let kind = match sheet.kind {
            SheetKind::Table => "Sample sheet",
            SheetKind::Manifest => "FragPipe manifest",
            SheetKind::MsstatsTmt => "MSstatsTMT annotation",
            SheetKind::Values => "A list of values",
        };
        ui.label(theme::bold(match file {
            Some(f) => format!("{kind}: {f} ({} rows)", sheet.rows.len()),
            None => format!("{kind} ({} rows)", sheet.rows.len()),
        }));
        let mut apply = false;
        let mut cancel = false;
        if sheet.kind == SheetKind::Values {
            let targets = st.selected.len();
            ui.horizontal_wrapped(|ui| {
                ui.label(format!("{} value(s) for the {targets} selected run(s), in the order shown: fill their", sheet.rows.len()));
                ComboBox::from_id_salt("design_values_field").selected_text(st.values_field.label()).show_ui(ui, |ui| {
                    for f in Field::ALL {
                        ui.selectable_value(&mut st.values_field, f, f.label());
                    }
                });
                apply = ui.add_enabled(targets > 0, egui::Button::new("Fill")).clicked();
                cancel = ui.button("Cancel").clicked();
            });
        } else {
            egui::Grid::new("design_sheet_columns").striped(true).show(ui, |ui| {
                for (i, h) in sheet.header.iter().enumerate() {
                    ui.label(RichText::new(h).strong());
                    ComboBox::from_id_salt(("design_sheet_target", i)).selected_text(sheet.targets[i].label()).show_ui(ui, |ui| {
                        for t in Target::CHOICES {
                            ui.selectable_value(&mut sheet.targets[i], t, t.label());
                        }
                    });
                    let examples: Vec<&str> = sheet.rows.iter().take(3).filter_map(|r| r.get(i).map(String::as_str)).collect();
                    ui.label(RichText::new(examples.join(", ")).color(theme::muted(ui)));
                    ui.end_row();
                }
            });
            let file_col = sheet.targets.iter().position(|t| *t == Target::File);
            let matched = match file_col {
                Some(c) => sheet.rows.iter().filter(|r| r.get(c).is_some_and(|v| design::match_run(v, paths).is_some())).count(),
                None => 0,
            };
            ui.horizontal_wrapped(|ui| {
                match file_col {
                    Some(_) => ui.label(format!("{matched} of {} rows name a run", sheet.rows.len())),
                    None => ui.label(RichText::new("Choose the column that names each run (Run (file))").color(theme::status_of(ui).warn)),
                };
                apply = ui.add_enabled(matched > 0, egui::Button::new("Import")).clicked();
                cancel = ui.button("Cancel").clicked();
            });
        }
        if cancel {
            st.sheet = None;
        }
        if apply {
            let (sheet, _) = st.sheet.take().expect("shown");
            st.checkpoint(s);
            if sheet.kind == SheetKind::Values {
                let targets = st.targets(paths, order);
                let values: Vec<String> = sheet.rows.iter().map(|r| r.first().cloned().unwrap_or_default()).collect();
                let pairs: Vec<(String, String)> = targets.into_iter().zip(values).collect();
                let refused = apply_values(&mut s.design, &pairs, st.values_field);
                st.say(format!("{} filled for {} run(s){}", st.values_field.label(), pairs.len(), refused_text(refused)), Level::Ok);
            } else {
                let channels = s.tmt.channels(&s.iso.reporter_mz);
                let report = design::apply_sheet(&mut s.design, &mut s.iso.plexes, &sheet, paths, isobaric, &channels);
                let level = if report.unmatched.is_empty() && report.refused == 0 { Level::Ok } else { Level::Warn };
                st.say(format!("Imported: {}", report.text()), level);
            }
        }
    });
}

fn refused_text(refused: usize) -> String {
    match refused {
        0 => String::new(),
        n => format!(" ({n} value(s) were not numbers or run types)"),
    }
}

/// Set `field` of runs from their values: conditions numbered as they join
/// (runs of one value together, in order); others as given. Returns the
/// values a numeric field (or the type) could not take.
fn apply_values(design: &mut Design, pairs: &[(String, String)], field: Field) -> usize {
    if field == Field::Condition {
        let mut groups: Vec<(String, Vec<String>)> = Vec::new();
        for (f, v) in pairs {
            match groups.iter_mut().find(|(g, _)| g == v) {
                Some((_, files)) => files.push(f.clone()),
                None => groups.push((v.clone(), vec![f.clone()])),
            }
        }
        for (value, files) in groups {
            design.set_condition(&files, &value);
        }
        return 0;
    }
    let mut refused = 0;
    for (f, v) in pairs {
        if !design.row_mut(f).set(field, v) {
            refused += 1;
        }
    }
    design.prune();
    refused
}

/// Filter, and select all, none or the others
fn selection_bar(ui: &mut Ui, st: &mut DesignUi, paths: &[String], order: &[usize]) {
    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("Show").color(theme::muted(ui)));
        ui.add(TextEdit::singleline(&mut st.filter).hint_text("filter: name, condition, batch, plex").desired_width(220.0));
        ui.checkbox(&mut st.unassigned_only, "only runs not assigned yet");
        ui.separator();
        if ui.button("Select all").on_hover_text("Ctrl+A: the runs shown").clicked() {
            st.selected = order.iter().map(|&i| file_name(&paths[i]).to_string()).collect();
        }
        if ui.button("None").on_hover_text("Esc").clicked() {
            st.selected.clear();
        }
        if ui.button("Invert").clicked() {
            let shown: BTreeSet<String> = order.iter().map(|&i| file_name(&paths[i]).to_string()).collect();
            st.selected = shown.difference(&st.selected).cloned().collect();
        }
        ui.label(
            RichText::new(format!("{} of {} runs selected ({} shown)", st.selected.len(), paths.len(), order.len())).color(theme::muted(ui)),
        );
    });
}

/// Set fields of the selected runs
fn edit_bar(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], isobaric: bool, crosslinking: bool) {
    let targets = st.targets(paths, order);
    let n = targets.len();
    let any = n > 0;
    let none_tip = "Select runs first: click, drag, Shift+click, Ctrl+click or Ctrl+A";
    ui.add_space(2.0);
    egui::Frame::group(ui.style()).show(ui, |ui| {
        ui.label(theme::bold(if any { format!("Set for the {n} selected run(s)") } else { "Set for the selected runs".to_string() }));
        if !isobaric {
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("Condition").color(theme::muted(ui)));
                let r = ui.add(TextEdit::singleline(&mut st.condition).hint_text("Control").desired_width(150.0));
                let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                let set = ui
                    .add_enabled(any, egui::Button::new("Set"))
                    .on_hover_text("Each run gets the condition's next free biological replicate, in the order shown; a run whose fraction follows the previous run's joins its sample.")
                    .on_disabled_hover_text(none_tip)
                    .clicked();
                if (set || enter) && any {
                    st.checkpoint(s);
                    let text = st.condition.clone();
                    s.design.set_condition(&targets, &text);
                    st.say(format!("{n} run(s) given condition {}", text.trim()), Level::Ok);
                    // runs named as fractions, without fraction numbers: each
                    // became a sample of its own
                    if let Some(hint) = fraction_hint(s, st, paths, &targets) {
                        st.say(hint, Level::Warn);
                    }
                }
                if ui
                    .add_enabled(any, egui::Button::new("Renumber replicates"))
                    .on_hover_text("Number the biological replicates of the selected runs' conditions 1, 2, ... in the order shown (runs that shared a number keep sharing one)")
                    .on_disabled_hover_text(none_tip)
                    .clicked()
                {
                    st.checkpoint(s);
                    let conditions: BTreeSet<String> =
                        targets.iter().map(|f| s.design.get(f).condition).filter(|c| !c.is_empty()).collect();
                    let all: Vec<String> = order.iter().map(|&i| file_name(&paths[i]).to_string()).collect();
                    s.design.renumber(&all, &conditions);
                    st.say(format!("Replicates renumbered in {} condition(s)", conditions.len()), Level::Ok);
                }
                ui.separator();
                ui.label(RichText::new("Bio rep").color(theme::muted(ui)));
                ui.add(egui::DragValue::new(&mut st.bio_rep).range(1..=9999));
                if ui.add_enabled(any, egui::Button::new("Set")).on_disabled_hover_text(none_tip).clicked() {
                    st.checkpoint(s);
                    s.design.set_field(&targets, Field::BioRep, &st.bio_rep.to_string());
                }
            });
        }
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("Replicates").color(theme::muted(ui)));
            if !isobaric
                && ui
                    .add_enabled(any, egui::Button::new("Fractions of one sample"))
                    .on_hover_text(
                        "The selected runs are the fractions (SEC, SCX, high-pH ...) of one sample: one column in the tables, \
                         their intensities summed. Condition: the one typed in the box, else the first run's; the first run's \
                         replicate (else the condition's next one); fractions 1, 2, ... in the order shown, unless they have \
                         fraction numbers already.",
                    )
                    .on_disabled_hover_text(none_tip)
                    .clicked()
            {
                st.checkpoint(s);
                let text = st.condition.clone();
                match s.design.fractions(&targets, &text) {
                    Ok((condition, rep)) => st.say(format!("{n} run(s): the fractions of sample {condition}_{rep}"), Level::Ok),
                    Err(e) => st.say(e, Level::Warn),
                }
            }
            if ui
                .add_enabled(any, egui::Button::new("Injections of one sample"))
                .on_hover_text("The selected runs are technical replicates of one sample: the first run's condition and replicate, tech reps 1, 2, ... in the order shown")
                .on_disabled_hover_text(none_tip)
                .clicked()
            {
                st.checkpoint(s);
                s.design.injections(&targets);
                st.say(format!("{n} run(s): technical replicates of one sample"), Level::Ok);
            }
            if ui
                .add_enabled(any, egui::Button::new("Number fractions 1..n"))
                .on_hover_text("Fractions 1, 2, ... in the order shown")
                .on_disabled_hover_text(none_tip)
                .clicked()
            {
                st.checkpoint(s);
                s.design.number(&targets, Field::Fraction);
            }
            for (label, field) in [("Clear tech reps", Field::TechRep), ("Clear fractions", Field::Fraction)] {
                if ui.add_enabled(any, egui::Button::new(label)).on_disabled_hover_text(none_tip).clicked() {
                    st.checkpoint(s);
                    s.design.set_field(&targets, field, "");
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("Batch").color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.batch).hint_text("20261212").desired_width(110.0));
            if ui.add_enabled(any, egui::Button::new("Set")).on_disabled_hover_text(none_tip).clicked() {
                st.checkpoint(s);
                let text = st.batch.clone();
                s.design.set_field(&targets, Field::Batch, &text);
            }
            if isobaric {
                ui.separator();
                ui.label(RichText::new("Plex").color(theme::muted(ui)));
                ui.add(TextEdit::singleline(&mut st.plex).hint_text("P1").desired_width(90.0));
                if ui
                    .add_enabled(any, egui::Button::new("Set"))
                    .on_hover_text("The selected runs are the fractions of this plex")
                    .on_disabled_hover_text(none_tip)
                    .clicked()
                {
                    st.checkpoint(s);
                    let text = st.plex.clone();
                    s.design.set_field(&targets, Field::Plex, &text);
                    st.say(format!("{n} run(s) in plex {}", text.trim()), Level::Ok);
                }
            }
            ui.separator();
            ui.label(RichText::new("Type").color(theme::muted(ui)));
            ComboBox::from_id_salt("design_type").selected_text(type_label(st.run_type, crosslinking)).show_ui(ui, |ui| {
                for t in RunType::ALL {
                    ui.selectable_value(&mut st.run_type, t, type_label(t, crosslinking));
                }
            });
            if ui
                .add_enabled(any, egui::Button::new("Set"))
                .on_hover_text(Column::Type.tip())
                .on_disabled_hover_text(none_tip)
                .clicked()
            {
                st.checkpoint(s);
                for f in &targets {
                    s.design.row_mut(f).run_type = st.run_type;
                }
                s.design.prune();
            }
            ui.separator();
            if ui
                .add_enabled(any, egui::Button::new("Clear"))
                .on_hover_text("Forget everything about the selected runs (Undo brings it back)")
                .on_disabled_hover_text(none_tip)
                .clicked()
            {
                st.checkpoint(s);
                s.design.clear(&targets);
                st.say(format!("{n} run(s) cleared"), Level::Info);
            }
        });
    });
}

/// File-name tokens, suggestions and regular expressions
fn parse_panel(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], isobaric: bool) {
    // isobaric runs have plexes, not conditions
    if isobaric && st.target == Field::Condition {
        st.target = Field::Plex;
    }
    egui::CollapsingHeader::new(theme::bold("Parse file names")).id_salt("design_parse").default_open(true).show(ui, |ui| {
        let targets = st.targets_or_shown(paths, order);
        let path_of = |name: &str| paths.iter().find(|p| file_name(p) == name).cloned().unwrap_or_else(|| name.to_string());
        let target_paths: Vec<String> = targets.iter().map(|n| path_of(n)).collect();
        let whom = if st.selected.is_empty() { format!("all {} runs shown", targets.len()) } else { format!("the {} selected run(s)", targets.len()) };
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("Split at").color(theme::muted(ui)));
            let mut changed = false;
            for (c, label) in [('_', "_"), ('-', "-"), (' ', "space"), ('.', ".")] {
                let mut on = st.splitter.delimiters.contains(c);
                if ui.checkbox(&mut on, label).changed() {
                    changed = true;
                    if on {
                        st.splitter.delimiters.push(c);
                    } else {
                        st.splitter.delimiters.retain(|x| x != c);
                    }
                }
            }
            let mut other: String = st.splitter.delimiters.chars().filter(|c| !"_- .".contains(*c)).collect();
            if ui.add(TextEdit::singleline(&mut other).hint_text("other").desired_width(48.0)).on_hover_text("More delimiter characters").changed() {
                changed = true;
                st.splitter.delimiters = st.splitter.delimiters.chars().filter(|c| "_- .".contains(*c)).chain(other.chars()).collect();
            }
            changed |= ui.checkbox(&mut st.splitter.split_alnum, "letters | digits").on_hover_text("Ctrl3 is Ctrl and 3").changed();
            changed |= ui.checkbox(&mut st.splitter.from_end, "count from the end").on_hover_text("When names have different numbers of tokens, positions from the end may still line up").changed();
            changed |= ui.checkbox(&mut st.splitter.with_folder, "folder name first").on_hover_text("The run's folder is token 1 (FragPipe's By parent directory)").changed();
            if changed {
                st.picked.clear();
                st.suggestions = None;
            }
        });
        // the tokens of the first run, to click
        if let Some(first) = target_paths.first() {
            let tokens = st.splitter.tokens(first);
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new(format!("Tokens of {}:", file_name(first))).color(theme::muted(ui)));
                for (i, t) in tokens.iter().enumerate() {
                    let position = st.splitter.position_of(tokens.len(), i);
                    let on = st.picked.contains(&position);
                    let r = ui.selectable_label(on, RichText::new(t).monospace()).on_hover_text(format!(
                        "Position {} from the {}. Click to pick it; Shift+click to add it to the picked ones (joined).",
                        position + 1,
                        if st.splitter.from_end { "end" } else { "start" }
                    ));
                    if r.clicked() {
                        if ui.input(|i| i.modifiers.shift) {
                            if on {
                                st.picked.retain(|&p| p != position);
                            } else {
                                st.picked.push(position);
                            }
                        } else {
                            st.picked = vec![position];
                        }
                    }
                }
            });
        }
        if !st.picked.is_empty() {
            let values: Vec<Option<String>> = target_paths.iter().map(|p| st.splitter.pick(p, &st.picked, &st.joiner)).collect();
            let missing = values.iter().filter(|v| v.is_none()).count();
            let mut distinct: Vec<String> = Vec::new();
            for v in values.iter().flatten() {
                if !distinct.contains(v) {
                    distinct.push(v.clone());
                }
            }
            ui.horizontal_wrapped(|ui| {
                let shown: Vec<&str> = distinct.iter().take(6).map(String::as_str).collect();
                ui.label(format!(
                    "Picked: {}{} in {whom}{}",
                    shown.join(", "),
                    if distinct.len() > 6 { format!(", ... ({} values)", distinct.len()) } else { String::new() },
                    if missing > 0 { format!("; {missing} run(s) lack it") } else { String::new() }
                ));
                ui.label(RichText::new("Use as").color(theme::muted(ui)));
                ComboBox::from_id_salt("design_pick_target").selected_text(st.target.label()).show_ui(ui, |ui| {
                    for f in Field::ALL {
                        if f == Field::Plex && !isobaric || f == Field::Condition && isobaric {
                            continue;
                        }
                        ui.selectable_value(&mut st.target, f, f.label());
                    }
                });
                if st.picked.len() > 1 {
                    ui.label(RichText::new("joined by").color(theme::muted(ui)));
                    ui.add(TextEdit::singleline(&mut st.joiner).desired_width(28.0));
                }
                if ui.button("Apply").clicked() {
                    st.checkpoint(s);
                    let pairs: Vec<(String, String)> = targets
                        .iter()
                        .zip(&values)
                        .filter_map(|(n, v)| v.clone().map(|v| (n.clone(), v)))
                        .collect();
                    let refused = apply_values(&mut s.design, &pairs, st.target);
                    st.say(format!("{} set for {} run(s) from the file names{}", st.target.label(), pairs.len(), refused_text(refused)), Level::Ok);
                }
            });
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .button("Suggest from the names")
                .on_hover_text("What each token position seems to hold, over the selected runs (or all shown)")
                .clicked()
            {
                st.suggestions = Some(design::suggest(&st.splitter, &target_paths));
            }
            if st.suggestions.is_some() && ui.small_button("✖").on_hover_text("Close the suggestions").clicked() {
                st.suggestions = None;
            }
        });
        if let Some(found) = st.suggestions.clone() {
            match found {
                Err((lo, hi)) => {
                    ui.label(
                        RichText::new(format!(
                            "The names split into {lo} to {hi} tokens: switch a delimiter off (a - inside a condition, say), or count from the end"
                        ))
                        .color(theme::status_of(ui).warn),
                    );
                }
                Ok(list) => {
                    egui::Grid::new("design_suggestions").striped(true).show(ui, |ui| {
                        for g in list {
                            ui.label(format!("Token {}", g.position + 1));
                            let shown: Vec<&str> = g.values.iter().take(5).map(String::as_str).collect();
                            ui.label(RichText::new(format!("{}{}", shown.join(", "), if g.values.len() > 5 { ", ..." } else { "" })).monospace());
                            ui.label(RichText::new(g.guess.describe()).color(theme::muted(ui)));
                            match g.guess.field().filter(|f| !(isobaric && *f == Field::Condition)) {
                                Some(f) => {
                                    if ui.button(format!("Use as {}", f.label())).clicked() {
                                        st.checkpoint(s);
                                        let pairs: Vec<(String, String)> = targets
                                            .iter()
                                            .zip(&target_paths)
                                            .filter_map(|(n, p)| st.splitter.token(p, g.position).map(|v| (n.clone(), v)))
                                            .collect();
                                        let refused = apply_values(&mut s.design, &pairs, f);
                                        st.say(format!("{} set for {} run(s){}", f.label(), pairs.len(), refused_text(refused)), Level::Ok);
                                    }
                                }
                                None => {
                                    ui.label("");
                                }
                            }
                            ui.end_row();
                        }
                    });
                }
            }
        }
        // a regular expression with named groups
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("Regular expression").color(theme::muted(ui))).on_hover_text(REGEX_TIP);
            ui.add(
                TextEdit::singleline(&mut st.regex)
                    .hint_text(r"^(?<date>\d{8})_[^_]+_(?<condition>[^_]+)_\d+$")
                    .font(egui::TextStyle::Monospace)
                    .desired_width(420.0),
            );
        });
        if !st.regex.trim().is_empty() {
            if st.regex_cache.as_ref().is_none_or(|(t, _)| *t != st.regex) {
                let compiled = regex::Regex::new(st.regex.trim()).map_err(|e| e.to_string());
                st.regex_cache = Some((st.regex.clone(), compiled));
            }
            match st.regex_cache.as_ref().map(|(_, r)| r) {
                Some(Err(e)) => {
                    let first = e.lines().last().unwrap_or(e).trim().to_string();
                    ui.label(RichText::new(format!("Not a regular expression: {first}")).color(theme::status_of(ui).bad));
                }
                Some(Ok(re)) => {
                    let re = re.clone();
                    let groups = design::regex_groups(&re);
                    let used: Vec<String> = groups
                        .iter()
                        .map(|(g, f)| match f {
                            Some(f) => format!("{g} → {}", f.label()),
                            None => format!("{g} → ignored"),
                        })
                        .collect();
                    if groups.is_empty() {
                        ui.label(RichText::new("Name the groups that fill fields: (?<condition>...), (?<rep>...)").color(theme::status_of(ui).warn));
                    } else {
                        ui.label(RichText::new(used.join(", ")).color(theme::muted(ui)));
                    }
                    let found: Vec<Option<Vec<(Field, String)>>> = target_paths.iter().map(|p| design::regex_values(&re, p)).collect();
                    let matched = found.iter().filter(|v| v.is_some()).count();
                    for (p, v) in target_paths.iter().zip(&found).take(4) {
                        let text = match v {
                            Some(v) if !v.is_empty() => v.iter().map(|(f, x)| format!("{} {x}", f.label())).collect::<Vec<_>>().join(", "),
                            Some(_) => "matches, no named group".to_string(),
                            None => "no match".to_string(),
                        };
                        ui.label(RichText::new(format!("{}  →  {text}", file_name(p))).monospace().size(12.0));
                    }
                    ui.horizontal(|ui| {
                        ui.label(format!("{matched} of {} run(s) match", target_paths.len()));
                        if ui.add_enabled(matched > 0, egui::Button::new(format!("Apply to {whom}"))).clicked() {
                            st.checkpoint(s);
                            let rows: Vec<(String, Vec<(Field, String)>)> =
                                targets.iter().zip(found).filter_map(|(n, v)| v.map(|v| (n.clone(), v))).collect();
                            let refused = apply_fields(&mut s.design, &rows);
                            st.say(format!("{} run(s) set from the regular expression{}", rows.len(), refused_text(refused)), Level::Ok);
                        }
                    });
                }
                None => {}
            }
        }
    });
}

/// When runs given a condition have fraction tokens in their names but no
/// fraction numbers, each became a sample of its own: what to do instead
fn fraction_hint(s: &Settings, st: &DesignUi, paths: &[String], targets: &[String]) -> Option<String> {
    if targets.len() < 2 || targets.iter().any(|f| s.design.get(f).fraction.is_some()) {
        return None;
    }
    let target_paths: Vec<String> =
        targets.iter().map(|n| paths.iter().find(|p| file_name(p) == n).cloned().unwrap_or_else(|| n.clone())).collect();
    let found = design::suggest(&st.splitter, &target_paths)
        .or_else(|_| design::suggest(&Splitter { from_end: true, ..st.splitter.clone() }, &target_paths))
        .ok()?;
    let g = found.iter().find(|g| g.guess == design::Guess::Fraction)?;
    let shown: Vec<&str> = g.values.iter().take(3).map(String::as_str).collect();
    Some(format!(
        "These runs' names hold fractions ({}, ...), so each run became a sample of its own. For fractionated samples, \
         select each sample's runs and use Fractions of one sample, or pick that token as Fraction before setting the condition.",
        shown.join(", ")
    ))
}

/// Fields of runs from a regular expression: a condition with a replicate
/// group is set as found; without one, its runs are numbered as they join
fn apply_fields(design: &mut Design, rows: &[(String, Vec<(Field, String)>)]) -> usize {
    let with_rep = rows.iter().any(|(_, v)| v.iter().any(|(f, _)| *f == Field::BioRep));
    let mut refused = 0;
    let mut conditions: Vec<(String, String)> = Vec::new();
    for (file, values) in rows {
        for (f, v) in values {
            if *f == Field::Condition && !with_rep {
                conditions.push((file.clone(), v.clone()));
            } else if !design.row_mut(file).set(*f, v) {
                refused += 1;
            }
        }
    }
    refused += apply_values(design, &conditions, Field::Condition);
    design.prune();
    refused
}

/// The runs' table: a row each, drawn only when shown
fn runs_table(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], isobaric: bool, crosslinking: bool) {
    ui.add_space(4.0);
    let label_names = label_names(s);
    let cols = columns(isobaric, !label_names.is_empty());
    let full = ui.available_width().max(560.0);
    let fixed: f32 = cols.iter().map(|c| c.width()).sum();
    let run_w = (full - fixed).max(220.0);
    let width_of = |c: Column| if c == Column::Run { run_w } else { c.width() };
    let files: Vec<String> = paths.iter().map(|p| file_name(p).to_string()).collect();
    let conditions: Vec<String> = s.design.conditions(&files).into_iter().map(|(c, _)| c).collect();
    let label_conditions = s.design.label_conditions(&files);

    // the header: click to sort
    let (hrect, _) = ui.allocate_exact_size(vec2(full, ROW), Sense::hover());
    let mut x = hrect.left();
    for &c in &cols {
        let r = Rect::from_min_size(pos2(x, hrect.top()), vec2(width_of(c), ROW));
        let resp = ui.interact(r, ui.id().with(("design_head", c as u8)), Sense::click());
        let arrow = match st.sort {
            Some((sc, true)) if sc == c => " ▲",
            Some((sc, false)) if sc == c => " ▼",
            _ => "",
        };
        let color = if resp.hovered() { ui.visuals().strong_text_color() } else { theme::muted(ui) };
        ui.painter().text(r.left_center() + vec2(6.0, 0.0), Align2::LEFT_CENTER, format!("{}{arrow}", c.label()), FontId::proportional(13.5), color);
        if resp.clicked() {
            st.sort = match st.sort {
                Some((sc, true)) if sc == c => Some((c, false)),
                Some((sc, false)) if sc == c => None,
                _ => Some((c, true)),
            };
        }
        resp.on_hover_text(c.tip());
        x += width_of(c);
    }
    ui.painter().hline(hrect.x_range(), hrect.bottom(), ui.visuals().widgets.noninteractive.bg_stroke);

    if order.is_empty() {
        note(ui, "No run matches the filter.");
        return;
    }
    let pointer = ui.input(|i| i.pointer.interact_pos());
    let down = ui.input(|i| i.pointer.primary_down());
    if !down {
        st.drag_from = None;
    }
    let mods = ui.input(|i| i.modifiers);
    let height = (order.len() as f32 * ROW).clamp(ROW * 3.0, 460.0);
    let name_of = |k: usize| file_name(&paths[order[k]]).to_string();
    ui.scope(|ui| {
        ui.spacing_mut().item_spacing.y = 0.0;
        egui::ScrollArea::vertical()
            .id_salt("design_runs")
            .max_height(height)
            .auto_shrink([false, true])
            .show_rows(ui, ROW, order.len(), |ui, range| {
                let visible = ui.clip_rect();
                let (first, last) = (range.start, range.end.saturating_sub(1));
                let extend = |st: &mut DesignUi, to: usize| {
                    if let Some(from) = st.drag_from {
                        let mut sel = st.drag_base.clone();
                        for j in from.min(to)..=from.max(to) {
                            sel.insert(name_of(j));
                        }
                        st.selected = sel;
                    }
                };
                for k in range {
                    let name = name_of(k);
                    let (rect, resp) = ui.allocate_exact_size(vec2(full, ROW), Sense::click_and_drag());
                    let is_selected = st.selected.contains(&name);
                    resp.widget_info(|| egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel, true, is_selected, &name));
                    // selecting: click, Shift+click, Ctrl+click, drag
                    if resp.drag_started() {
                        st.drag_base = if mods.command { st.selected.clone() } else { BTreeSet::new() };
                        st.drag_from = Some(k);
                        st.anchor = Some(k);
                        st.editing = None;
                    }
                    if let (Some(_), Some(pt)) = (st.drag_from, pointer) {
                        if down && pt.y >= rect.top() && pt.y < rect.bottom() {
                            extend(st, k);
                        }
                    }
                    if resp.clicked() {
                        if mods.shift {
                            let from = st.anchor.unwrap_or(k);
                            if !mods.command {
                                st.selected.clear();
                            }
                            for j in from.min(k)..=from.max(k) {
                                st.selected.insert(name_of(j));
                            }
                        } else if mods.command {
                            if !st.selected.remove(&name) {
                                st.selected.insert(name.clone());
                            }
                            st.anchor = Some(k);
                        } else {
                            st.selected = [name.clone()].into();
                            st.anchor = Some(k);
                        }
                    }
                    if resp.secondary_clicked() && !st.selected.contains(&name) {
                        st.selected = [name.clone()].into();
                        st.anchor = Some(k);
                    }
                    // typing into a cell
                    if resp.double_clicked() {
                        if let Some(pt) = pointer {
                            let mut x = rect.left();
                            for &c in &cols {
                                if pt.x >= x && pt.x < x + width_of(c) && !matches!(c, Column::Run | Column::Type) {
                                    st.edit_text = c.field().map(|f| s.design.get(&name).get(f)).unwrap_or_default();
                                    st.editing = Some((name.clone(), c));
                                    st.edit_focus = true;
                                }
                                x += width_of(c);
                            }
                        }
                    }
                    let selected = st.selected.contains(&name);
                    let visuals = ui.visuals().clone();
                    let painter = ui.painter_at(rect);
                    if selected {
                        painter.rect_filled(rect, 0.0, visuals.selection.bg_fill);
                    } else if resp.hovered() {
                        painter.rect_filled(rect, 0.0, visuals.widgets.hovered.weak_bg_fill);
                    } else if k % 2 == 1 {
                        painter.rect_filled(rect, 0.0, visuals.faint_bg_color);
                    }
                    let text_color = if selected { visuals.strong_text_color() } else { visuals.text_color() };
                    let r = s.design.get(&name);
                    let mut x = rect.left();
                    for &c in &cols {
                        let cell = Rect::from_min_size(pos2(x, rect.top()), vec2(width_of(c), ROW));
                        x += width_of(c);
                        if st.editing.as_ref().is_some_and(|(f, col)| *f == name && *col == c) {
                            let edit = ui.put(cell.shrink2(vec2(2.0, 1.0)), TextEdit::singleline(&mut st.edit_text).margin(vec2(4.0, 1.0)));
                            if st.edit_focus {
                                edit.request_focus();
                                st.edit_focus = false;
                            }
                            let escape = ui.input(|i| i.key_pressed(egui::Key::Escape));
                            if escape {
                                st.editing = None;
                            } else if edit.lost_focus() {
                                if let Some(field) = c.field() {
                                    st.checkpoint(s);
                                    let text = st.edit_text.clone();
                                    let refused = s.design.set_field(&[name.clone()], field, &text);
                                    if !refused.is_empty() {
                                        st.say(format!("{}: {text:?} is not a number", field.label()), Level::Warn);
                                    }
                                }
                                st.editing = None;
                            }
                            continue;
                        }
                        let painter = painter.with_clip_rect(cell.intersect(rect));
                        let left = cell.left_center() + vec2(6.0, 0.0);
                        match c {
                            Column::Run => {
                                let job = name_job(ui, st, &paths[order[k]], &name, selected, cell.width() - 10.0, text_color);
                                let galley = ui.fonts(|f| f.layout_job(job));
                                painter.galley(pos2(left.x, cell.center().y - galley.size().y / 2.0), galley, text_color);
                            }
                            Column::Type => {
                                let color = match r.run_type {
                                    RunType::Sample => theme::muted(ui),
                                    RunType::Linear => theme::accent_text(ui),
                                    RunType::Identify => theme::status_of(ui).warn,
                                    RunType::Exclude => theme::status_of(ui).bad,
                                };
                                painter.text(left, Align2::LEFT_CENTER, type_label(r.run_type, crosslinking), FontId::proportional(13.0), color);
                            }
                            Column::Condition if !r.condition.is_empty() => {
                                let i = conditions.iter().position(|x| *x == r.condition).unwrap_or(0);
                                let galley = ui.fonts(|f| f.layout_no_wrap(r.condition.clone(), FontId::proportional(13.0), text_color));
                                let chip = Rect::from_min_size(
                                    pos2(cell.left() + 3.0, cell.center().y - 9.0),
                                    vec2((galley.size().x + 14.0).min(cell.width() - 6.0), 18.0),
                                );
                                painter.rect_filled(chip, 5.0, tint(condition_color(i), 90));
                                painter.galley(pos2(chip.left() + 7.0, chip.center().y - galley.size().y / 2.0), galley, text_color);
                            }
                            Column::Labels => {
                                // each label's condition: its letter and a chip
                                let mut x = cell.left() + 3.0;
                                for label in &label_names {
                                    let Some(condition) = r.labels.get(label) else { continue };
                                    let i = label_conditions.iter().position(|c| c == condition).unwrap_or(0);
                                    let galley = ui.fonts(|f| {
                                        f.layout_no_wrap(format!("{} {condition}", label_letter(label)), FontId::proportional(12.5), text_color)
                                    });
                                    let chip = Rect::from_min_size(pos2(x, cell.center().y - 9.0), vec2(galley.size().x + 12.0, 18.0));
                                    painter.rect_filled(chip, 5.0, tint(condition_color(conditions.len() + i), 90));
                                    painter.galley(pos2(chip.left() + 6.0, chip.center().y - galley.size().y / 2.0), galley, text_color);
                                    x = chip.right() + 4.0;
                                }
                            }
                            _ => {
                                let text = c.field().map(|f| r.get(f)).unwrap_or_default();
                                painter.text(left, Align2::LEFT_CENTER, text, FontId::proportional(13.0), text_color);
                            }
                        }
                    }
                    let path = paths[order[k]].clone();
                    resp.on_hover_text_at_pointer(path).context_menu(|ui| row_menu(ui, s, st, paths, order, crosslinking));
                }
                // a drag past the edges: select to the edge, and scroll
                if let (Some(_), Some(pt), true) = (st.drag_from, pointer, down) {
                    if pt.y < visible.top() {
                        extend(st, first);
                        ui.scroll_with_delta(vec2(0.0, ROW));
                    } else if pt.y > visible.bottom() {
                        extend(st, last);
                        ui.scroll_with_delta(vec2(0.0, -ROW));
                    }
                }
            });
    });
}

/// A run's file name, the picked tokens marked (in the selected runs)
fn name_job(ui: &Ui, st: &DesignUi, path: &str, name: &str, selected: bool, width: f32, color: Color32) -> LayoutJob {
    let font = FontId::proportional(13.0);
    let mut job = LayoutJob::default();
    job.wrap = TextWrapping { max_width: width.max(20.0), max_rows: 1, break_anywhere: true, overflow_character: Some('…') };
    let plain = TextFormat { font_id: font.clone(), color, ..Default::default() };
    let spans = st.splitter.spans(name);
    let offset = usize::from(st.splitter.with_folder && !design::folder_name(path).is_empty());
    let n = spans.len() + offset;
    let marked: BTreeSet<usize> = if selected {
        st.picked.iter().filter_map(|&p| st.splitter.index_of(n, p)).filter(|&i| i >= offset).map(|i| i - offset).collect()
    } else {
        BTreeSet::new()
    };
    let mut at = 0;
    for (i, &(a, b)) in spans.iter().enumerate() {
        if !marked.contains(&i) {
            continue;
        }
        if a > at {
            job.append(&name[at..a], 0.0, plain.clone());
        }
        job.append(
            &name[a..b],
            0.0,
            TextFormat { font_id: font.clone(), color: theme::on_accent(ui), background: theme::accent(ui), ..Default::default() },
        );
        at = b;
    }
    if at < name.len() {
        job.append(&name[at..], 0.0, plain);
    }
    job
}

/// A run's right-click menu: for the selected runs
fn row_menu(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize], crosslinking: bool) {
    let targets = st.targets(paths, order);
    ui.label(RichText::new(format!("{} run(s)", targets.len())).color(theme::muted(ui)));
    ui.menu_button("Type", |ui| {
        for t in RunType::ALL {
            if ui.button(type_label(t, crosslinking)).clicked() {
                st.checkpoint(s);
                for f in &targets {
                    s.design.row_mut(f).run_type = t;
                }
                s.design.prune();
                ui.close_menu();
            }
        }
    });
    if s.tmt == Tmt::None && ui.button("Fractions of one sample").clicked() {
        st.checkpoint(s);
        let text = st.condition.clone();
        match s.design.fractions(&targets, &text) {
            Ok((condition, rep)) => st.say(format!("{} run(s): the fractions of sample {condition}_{rep}", targets.len()), Level::Ok),
            Err(e) => st.say(e, Level::Warn),
        }
        ui.close_menu();
    }
    if ui.button("Injections of one sample").clicked() {
        st.checkpoint(s);
        s.design.injections(&targets);
        ui.close_menu();
    }
    if ui.button("Number fractions 1..n").clicked() {
        st.checkpoint(s);
        s.design.number(&targets, Field::Fraction);
        ui.close_menu();
    }
    if let Some(first) = targets.first() {
        let condition = s.design.get(first).condition;
        if !condition.is_empty() && ui.button(format!("Select the runs of {condition}")).clicked() {
            st.selected = paths.iter().map(|p| file_name(p).to_string()).filter(|f| s.design.get(f).condition == condition).collect();
            ui.close_menu();
        }
    }
    if ui.button("Copy as a table").clicked() {
        let wanted: Vec<String> = paths.iter().filter(|p| st.selected.contains(file_name(p))).cloned().collect();
        ui.ctx().copy_text(table_text(s, &wanted, s.tmt != Tmt::None));
        ui.close_menu();
    }
    if ui.button("Clear").clicked() {
        st.checkpoint(s);
        s.design.clear(&targets);
        ui.close_menu();
    }
}

/// The conditions: rename (or merge), select their runs, renumber
fn conditions_panel(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize]) {
    let files: Vec<String> = paths.iter().map(|p| file_name(p).to_string()).collect();
    let conditions = s.design.conditions(&files);
    if conditions.is_empty() {
        return;
    }
    egui::CollapsingHeader::new(theme::bold(format!("Conditions ({})", conditions.len()))).id_salt("design_conditions").default_open(true).show(ui, |ui| {
        egui::Grid::new("design_condition_rows").striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
            for (i, (c, n)) in conditions.iter().enumerate() {
                let (swatch, _) = ui.allocate_exact_size(vec2(14.0, 14.0), Sense::hover());
                ui.painter().rect_filled(swatch, 3.0, condition_color(i));
                let text = st.renames.entry(c.clone()).or_insert_with(|| c.clone());
                let r = ui.add_sized([170.0, 20.0], TextEdit::singleline(text)).on_hover_text("Rename: type and press Enter. A name another condition has merges the two (its replicates numbered on).");
                if r.lost_focus() {
                    let new = text.trim().to_string();
                    if !new.is_empty() && new != *c {
                        st.checkpoint(s);
                        s.design.rename_condition(c, &new);
                        st.say(format!("{c} is now {new}"), Level::Ok);
                    }
                    st.renames.clear();
                }
                let (samples, most) = s.design.samples_of(&files, c);
                let text = match most {
                    0 | 1 => format!("{n} run(s), {samples} sample(s)"),
                    m => format!("{n} run(s): {samples} sample(s) of up to {m} fractions"),
                };
                ui.label(RichText::new(text).color(theme::muted(ui)));
                if ui.small_button("Select").clicked() {
                    st.selected = files.iter().filter(|f| s.design.get(f).condition == *c).cloned().collect();
                }
                if ui.small_button("Renumber").on_hover_text("Replicates 1, 2, ... in the order shown").clicked() {
                    st.checkpoint(s);
                    let all: Vec<String> = order.iter().map(|&i| file_name(&paths[i]).to_string()).collect();
                    s.design.renumber(&all, &[c.clone()].into());
                }
                ui.end_row();
            }
        });
    });
}

/// MS1 labelling: which condition each label carries in the selected runs,
/// label swaps, the reference the ratios are over, and what sage.exe will
/// make of them
fn labels_panel(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String], order: &[usize]) {
    let names = label_names(s);
    if names.is_empty() {
        return;
    }
    let files: Vec<String> = paths.iter().map(|p| file_name(p).to_string()).collect();
    let targets = st.targets(paths, order);
    let n = targets.len();
    st.label_text.resize(names.len(), String::new());
    let linker = !s.labels.enabled;
    heading(ui, "Labels");
    note(
        ui,
        &format!(
            "Optional: the condition each {} carries in each run. XNova's label tables then add each condition over the \
             reference, whichever label carries it: per sample, and their median over the samples. A replicate with the \
             labels the other way round (a label swap) points the same way as the others. For example: select the \
             forward runs, type Control and Treated in the boxes, Set labels; then select the reverse runs, Set labels \
             the same and Swap light and heavy.",
            if linker { "linker form (light, heavy)" } else { "label" }
        ),
    );
    ui.horizontal_wrapped(|ui| {
        for (i, label) in names.iter().enumerate() {
            ui.label(RichText::new(label).color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.label_text[i]).hint_text(if i == 0 { "Control" } else { "Treated" }).desired_width(110.0));
        }
        let none_tip = "Select runs first: click, drag, Shift+click, Ctrl+click or Ctrl+A";
        let set = ui
            .add_enabled(n > 0, egui::Button::new("Set labels"))
            .on_hover_text(format!("The {n} selected run(s) carry these conditions in these labels (an empty box: no condition there)"))
            .on_disabled_hover_text(none_tip);
        if set.clicked() {
            st.checkpoint(s);
            let labels: BTreeMap<String, String> = names.iter().cloned().zip(st.label_text.iter().cloned()).collect();
            s.design.set_labels(&targets, &labels);
            st.say(format!("{n} run(s): labels set"), Level::Ok);
        }
        let (first, last) = (&names[0], &names[names.len() - 1]);
        if ui
            .add_enabled(n > 0, egui::Button::new(format!("Swap {first} and {last}")))
            .on_hover_text("A label swap: the selected runs' two labels exchange their conditions")
            .on_disabled_hover_text(none_tip)
            .clicked()
        {
            st.checkpoint(s);
            s.design.swap_labels(&targets, first, last);
            st.say(format!("{n} run(s): {first} and {last} swapped"), Level::Ok);
        }
        if ui.add_enabled(n > 0, egui::Button::new("Clear")).on_disabled_hover_text(none_tip).clicked() {
            st.checkpoint(s);
            s.design.set_labels(&targets, &BTreeMap::new());
        }
    });
    let conditions = s.design.label_conditions(&files);
    if conditions.is_empty() {
        return;
    }
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("Ratios over").color(theme::muted(ui)));
        let shown = if s.reference_condition.is_empty() { "the first run's light".to_string() } else { s.reference_condition.clone() };
        ComboBox::from_id_salt("design_label_reference").selected_text(shown).show_ui(ui, |ui| {
            ui.selectable_value(&mut s.reference_condition, String::new(), "the first run's light")
                .on_hover_text("The condition the light label carries in the first run given labels");
            for c in &conditions {
                ui.selectable_value(&mut s.reference_condition, c.clone(), c);
            }
        })
        .response
        .on_hover_text("The reference condition: the denominator of every ratio between conditions (quant.reference_condition)");
    });
    if let Some((d, lc)) = label_conditions_of(s, &files, &names) {
        {
            let pairs = lc.pairs();
            let samples: BTreeSet<usize> = pairs.iter().map(|&(x, _)| x).collect();
            let over: BTreeSet<usize> = pairs.iter().map(|&(_, c)| c).collect();
            let swapped = lc.swapped();
            let (level, text) = if pairs.is_empty() {
                (Level::Warn, format!("No sample carries both {} and another condition: no ratios between conditions.", lc.reference()))
            } else {
                (
                    Level::Ok,
                    format!(
                        "{} over {}: {} sample(s){}",
                        over.iter().map(|&c| lc.conditions[c].as_str()).collect::<Vec<_>>().join(", "),
                        lc.reference(),
                        samples.len(),
                        match swapped.len() {
                            0 => String::new(),
                            k => format!(
                                ", {k} with the labels swapped ({})",
                                swapped.iter().map(|&x| d.samples[x].name.as_str()).collect::<Vec<_>>().join(", ")
                            ),
                        }
                    ),
                )
            };
            ui.label(RichText::new(text).color(level_color(ui, level)));
            for w in &lc.warnings {
                ui.label(RichText::new(w).color(level_color(ui, Level::Warn)));
            }
        }
    }
}

/// What a channel cell shows
fn cell_label(a: &ChannelAnnotation, plex: &str) -> (String, bool) {
    if a.role == ChannelRole::Bridge {
        ("Bridge".into(), true)
    } else if a.left_out() {
        ("empty".into(), false)
    } else if a.is_unset(plex) {
        ("not set".into(), false)
    } else if !a.condition.is_empty() {
        (format!("{} {}", a.condition, a.replicate).trim().to_string(), true)
    } else {
        (a.sample.clone(), true)
    }
}

/// Hyperplexing (MS1 labels on top of the isobaric ones): the SILAC labels'
/// names, light first; empty without
pub(crate) fn hyperplex_labels(s: &Settings) -> Vec<String> {
    if s.tmt == Tmt::None || !s.labels.enabled {
        return Vec::new();
    }
    s.labels.core().map(|c| c.names()).ok().filter(|n| n.len() > 1).unwrap_or_default()
}

/// A column of the plex grid: a plex, or one SILAC label's lane of it
type GridColumn = (String, Option<String>);

fn column_name((plex, label): &GridColumn) -> String {
    match label {
        Some(l) => format!("{plex} {l}"),
        None => plex.clone(),
    }
}

/// A bridge channel's sample: `Bridge_<plex>`, and a lane's `_<label>`
fn bridge_name(plex: &str, label: Option<&str>) -> String {
    match label {
        Some(l) => format!("Bridge_{plex}_{l}"),
        None => format!("Bridge_{plex}"),
    }
}

/// The plexes' channels: a grid in rainbow colours, roles, checks, planner
fn plex_section(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, paths: &[String]) {
    heading(ui, "Plexes and channels");
    let channels = s.tmt.channels(&s.iso.reporter_mz);
    if channels.is_empty() {
        note(ui, "The label type has no channels: give its reporter m/z on the Quantification tab.");
        return;
    }
    note(
        ui,
        "Each channel's sample: select cells (click, drag a rectangle, Ctrl+click), then give them a condition (replicates \
         numbered on over the plexes), mark the bridge (the pooled reference) or an empty or carrier channel. Conditions \
         are labels only: no normalization reads them. The checks below say when a layout would not hold.",
    );
    let files: Vec<String> = paths.iter().map(|p| file_name(p).to_string()).collect();
    let mut plexes = s.design.plexes(&files);
    for p in &s.iso.plexes {
        if !plexes.contains(&p.plex) {
            plexes.push(p.plex.clone());
        }
    }
    if plexes.is_empty() {
        plexes.push("plex1".into());
    }
    // hyperplexing: a sample per SILAC label, each label a lane of the plex
    let labels = hyperplex_labels(s);
    if !labels.is_empty() {
        ui.horizontal_wrapped(|ui| {
            let mut on = st.lanes || s.iso.has_lanes();
            let r = ui.checkbox(&mut on, "A sample per SILAC label").on_hover_text(format!(
                "Hyperplexing: SILAC labels ({}; Labeling, Quantification tab) on top of the isobaric ones, so each \
                 channel holds a sample per label.\n\
                 • off: every label's channels hold the plex's samples, reported as <sample>_<label> with the \
                 condition <condition>_<label>\n\
                 • on: a column per plex and label (a lane), each with samples and conditions of its own. Turning it \
                 on copies each plex's samples to its lanes as they are reported, so nothing changes until you edit \
                 them; turning it off keeps the {} lane's.\n\
                 Each label's channels are normalized apart: a lane needs its own bridge with Reference sample.",
                labels.join(", "),
                labels[0]
            ));
            if r.changed() {
                st.checkpoint(s);
                if on {
                    s.iso.split_lanes(&plexes, &labels, &channels);
                    st.say("A column per plex and SILAC label: give each label's channels their samples", Level::Ok);
                } else {
                    s.iso.merge_lanes(&plexes, &labels, &channels);
                    st.say(format!("Every label's channels hold the plex's samples again: the {} lane's kept", labels[0]), Level::Info);
                }
                st.lanes = on;
                st.cells.clear();
            }
        });
    } else if s.iso.has_lanes() {
        note(ui, "Channels are annotated per SILAC label, but the search has no MS1 labels (Labeling, Quantification tab): sage.exe reads each plex's own annotation only.");
    }
    let lanes_on = !labels.is_empty() && (st.lanes || s.iso.has_lanes());
    let lanes: Vec<Option<String>> = if lanes_on { labels.iter().cloned().map(Some).collect() } else { vec![None] };
    let cols: Vec<GridColumn> = plexes.iter().flat_map(|p| lanes.iter().map(move |l| (p.clone(), l.clone()))).collect();
    st.cells.retain(|&(k, c)| k < cols.len() && c < channels.len());
    let runs_of = |plex: &str| files.iter().filter(|f| {
        let r = s.design.get(f);
        r.run_type.quantified() && (r.plex == plex || (r.plex.is_empty() && plex == "plex1" && s.design.plexes(&files).is_empty()))
    }).count();

    // the grid
    let ann: Vec<Vec<ChannelAnnotation>> = cols.iter().map(|(p, l)| s.iso.lane_of(p, l.as_deref(), &channels)).collect();
    let label_w = 96.0;
    let col_w = 124.0;
    let pointer = ui.input(|i| i.pointer.interact_pos());
    let down = ui.input(|i| i.pointer.primary_down());
    let mods = ui.input(|i| i.modifiers);
    if !down {
        st.cell_drag = false;
    }
    let mut double: Option<(usize, usize)> = None;
    egui::ScrollArea::horizontal().id_salt("design_plex_grid").show(ui, |ui| {
        let total = label_w + col_w * cols.len() as f32;
        let (hrect, _) = ui.allocate_exact_size(vec2(total, CELL), Sense::hover());
        ui.painter().text(hrect.left_center() + vec2(4.0, 0.0), Align2::LEFT_CENTER, "Channel", FontId::proportional(13.0), theme::muted(ui));
        for (k, (plex, label)) in cols.iter().enumerate() {
            let r = Rect::from_min_size(pos2(hrect.left() + label_w + k as f32 * col_w, hrect.top()), vec2(col_w - 4.0, CELL));
            let resp = ui.interact(r, ui.id().with(("plex_head", k)), Sense::click());
            let at = ui.painter().text(r.left_center() + vec2(4.0, 0.0), Align2::LEFT_CENTER, plex, FontId::proportional(13.5), ui.visuals().strong_text_color());
            if let Some(l) = label {
                ui.painter().text(pos2(at.right() + 5.0, r.center().y), Align2::LEFT_CENTER, l, FontId::proportional(12.5), theme::muted(ui));
            }
            if resp.clicked() {
                if !mods.command {
                    st.cells.clear();
                }
                st.cells.extend((0..channels.len()).map(|c| (k, c)));
            }
            resp.on_hover_text(match label {
                Some(l) => format!("{} run(s) in {plex}; the {l} label's channels. Click to select them.", runs_of(plex)),
                None => format!("{} run(s) in {plex}. Click to select its channels.", runs_of(plex)),
            });
        }
        for (c, ch) in channels.iter().enumerate() {
            let (rrect, _) = ui.allocate_exact_size(vec2(total, CELL), Sense::hover());
            let color = channel_color(c, channels.len());
            // the channel: its colour, as a vial's cap, and its name
            let cap = Rect::from_min_size(pos2(rrect.left() + 4.0, rrect.top() + 4.0), vec2(12.0, CELL - 8.0));
            ui.painter().rect_filled(cap, 3.0, color);
            let name_rect = Rect::from_min_size(pos2(rrect.left(), rrect.top()), vec2(label_w - 6.0, CELL));
            let head = ui.interact(name_rect, ui.id().with(("channel_head", c)), Sense::click());
            ui.painter().text(pos2(cap.right() + 8.0, rrect.center().y), Align2::LEFT_CENTER, ch, FontId::monospace(13.0), ui.visuals().text_color());
            if head.clicked() {
                if !mods.command {
                    st.cells.clear();
                }
                st.cells.extend((0..cols.len()).map(|k| (k, c)));
            }
            head.on_hover_text("Click to select this channel in every plex");
            for (k, (plex, _)) in cols.iter().enumerate() {
                let name = column_name(&cols[k]);
                let cell = Rect::from_min_size(pos2(rrect.left() + label_w + k as f32 * col_w, rrect.top() + 1.0), vec2(col_w - 4.0, CELL - 2.0));
                let resp = ui.interact(cell, ui.id().with(("plex_cell", k, c)), Sense::click_and_drag());
                let is_selected = st.cells.contains(&(k, c));
                resp.widget_info(|| egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel, true, is_selected, format!("{name} {ch}")));
                if resp.drag_started() {
                    st.cell_base = if mods.command { st.cells.clone() } else { BTreeSet::new() };
                    st.cell_anchor = Some((k, c));
                    st.cell_drag = true;
                }
                if let (true, Some(pt), Some((ak, ac))) = (st.cell_drag && down, pointer, st.cell_anchor) {
                    if cell.contains(pt) {
                        let mut sel = st.cell_base.clone();
                        for kk in ak.min(k)..=ak.max(k) {
                            for cc in ac.min(c)..=ac.max(c) {
                                sel.insert((kk, cc));
                            }
                        }
                        st.cells = sel;
                    }
                }
                if resp.clicked() {
                    if mods.shift {
                        let (ak, ac) = st.cell_anchor.unwrap_or((k, c));
                        for kk in ak.min(k)..=ak.max(k) {
                            for cc in ac.min(c)..=ac.max(c) {
                                st.cells.insert((kk, cc));
                            }
                        }
                    } else if mods.command {
                        if !st.cells.remove(&(k, c)) {
                            st.cells.insert((k, c));
                        }
                        st.cell_anchor = Some((k, c));
                    } else {
                        st.cells = [(k, c)].into();
                        st.cell_anchor = Some((k, c));
                    }
                }
                if resp.double_clicked() {
                    double = Some((k, c));
                }
                let a = &ann[k][c];
                let (label, strong) = cell_label(a, plex);
                let alpha = if a.left_out() { 22 } else if a.is_unset(plex) { 34 } else { 70 };
                ui.painter().rect_filled(cell, 4.0, tint(color, alpha));
                if a.role == ChannelRole::Bridge {
                    ui.painter().rect_stroke(cell.shrink(1.0), 4.0, egui::Stroke::new(1.5_f32, color), egui::StrokeKind::Inside);
                }
                if st.cells.contains(&(k, c)) {
                    ui.painter().rect_stroke(cell, 4.0, egui::Stroke::new(2.0_f32, theme::accent(ui)), egui::StrokeKind::Outside);
                }
                let text_color = if strong { ui.visuals().strong_text_color() } else { theme::muted(ui) };
                let painter = ui.painter_at(cell);
                painter.text(cell.left_center() + vec2(6.0, 0.0), Align2::LEFT_CENTER, &label, FontId::proportional(12.5), text_color);
                let tip = match a.role {
                    ChannelRole::Bridge => format!("{name} {ch}: the bridge (pooled reference)"),
                    _ if a.left_out() => format!("{name} {ch}: empty (left out)"),
                    _ => format!("{name} {ch}: sample {}{}", a.sample, if a.condition.is_empty() { String::new() } else { format!(", condition {} replicate {}", a.condition, a.replicate) }),
                };
                resp.on_hover_text(tip);
            }
        }
    });
    if let Some((k, c)) = double {
        st.cells = [(k, c)].into();
        st.cell_sample = ann[k][c].sample.clone();
    }

    // what to do with the selected cells
    egui::Frame::group(ui.style()).show(ui, |ui| {
        let n = st.cells.len();
        ui.label(theme::bold(if n > 0 { format!("Set for the {n} selected channel(s)") } else { "Set for the selected channels".into() }));
        ui.horizontal_wrapped(|ui| {
            let any = n > 0;
            ui.label(RichText::new("Condition").color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.cell_condition).hint_text("Control").desired_width(130.0));
            if ui
                .add_enabled(any, egui::Button::new("Set"))
                .on_hover_text("Samples <condition>_<n>: replicates numbered on over the plexes, plex by plex")
                .clicked()
            {
                let condition = st.cell_condition.trim().to_string();
                if condition.is_empty() {
                    st.say("Type a condition first", Level::Warn);
                } else {
                    st.checkpoint(s);
                    set_cells(s, st, &cols, &channels, |a, _, _, rep| {
                        let rep = rep.unwrap_or(1);
                        *a = ChannelAnnotation {
                            channel: a.channel.clone(),
                            sample: format!("{condition}_{rep}"),
                            condition: condition.clone(),
                            replicate: rep.to_string(),
                            role: ChannelRole::Sample,
                        };
                    }, Some(&condition));
                }
            }
            if ui.add_enabled(any, egui::Button::new("Bridge")).on_hover_text("The pooled reference sample of each plex (Define reference: Reference sample); MSstatsTMT's Norm").clicked() {
                st.checkpoint(s);
                set_cells(s, st, &cols, &channels, |a, plex, label, _| {
                    *a = ChannelAnnotation { channel: a.channel.clone(), sample: bridge_name(plex, label), role: ChannelRole::Bridge, ..Default::default() };
                }, None);
            }
            if ui.add_enabled(any, egui::Button::new("Empty")).on_hover_text("No sample, or a carrier (boost) channel: left out of the normalization and the reports").clicked() {
                st.checkpoint(s);
                set_cells(s, st, &cols, &channels, |a, _, _, _| {
                    *a = ChannelAnnotation { channel: a.channel.clone(), sample: "NA".into(), role: ChannelRole::Empty, ..Default::default() };
                }, None);
            }
            ui.separator();
            ui.label(RichText::new("Sample").color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.cell_sample).hint_text("HEK_3").desired_width(120.0)).on_hover_text("The report column's name (double-click a cell to edit its own)");
            if ui.add_enabled(any, egui::Button::new("Set name")).clicked() {
                let name = st.cell_sample.trim().to_string();
                if !name.is_empty() {
                    st.checkpoint(s);
                    set_cells(s, st, &cols, &channels, |a, _, _, _| {
                        a.sample = name.clone();
                        if a.role == ChannelRole::Empty {
                            a.role = ChannelRole::Sample;
                        }
                    }, None);
                }
            }
            if ui.add_enabled(any, egui::Button::new("Clear")).on_hover_text("Back to <plex>_<channel>").clicked() {
                st.checkpoint(s);
                set_cells(s, st, &cols, &channels, |a, plex, _, _| {
                    *a = ChannelAnnotation { channel: a.channel.clone(), sample: format!("{plex}_{}", a.channel), ..Default::default() };
                }, None);
            }
        });
        ui.horizontal_wrapped(|ui| {
            if plexes.len() > 1
                && ui
                    .button(format!("Copy {}'s layout to every plex", plexes[0]))
                    .on_hover_text("The same conditions in the same channels, replicates numbered on; the bridge and empty channels too")
                    .clicked()
            {
                st.checkpoint(s);
                copy_layout(s, &plexes, &lanes, &channels);
            }
            ui.label(RichText::new("FragPipe annotation into").color(theme::muted(ui)));
            st.annotation_plex = st.annotation_plex.min(cols.len() - 1);
            ComboBox::from_id_salt("design_annotation_plex").selected_text(column_name(&cols[st.annotation_plex])).show_ui(ui, |ui| {
                for (k, col) in cols.iter().enumerate() {
                    ui.selectable_value(&mut st.annotation_plex, k, column_name(col));
                }
            });
            if ui.button("Import…").on_hover_text("A FragPipe annotation file (<experiment>_annotation.txt): one line per channel, its name and its sample; NA leaves it out; the sample holding the Ref sample tag is the bridge").clicked() {
                if let Some(path) = rfd::FileDialog::new().add_filter("Annotation", &["txt", "tsv"]).pick_file() {
                    match std::fs::read_to_string(&path).map_err(|e| e.to_string()).and_then(|t| crate::isobaric::parse_annotation(&t)) {
                        Ok(found) => {
                            st.checkpoint(s);
                            let (plex, label) = cols[st.annotation_plex].clone();
                            let tag = s.iso.ref_tag.trim().to_string();
                            let mut rows = s.iso.lane_of(&plex, label.as_deref(), &channels);
                            for mut a in found {
                                if a.sample.eq_ignore_ascii_case("NA") {
                                    a.role = ChannelRole::Empty;
                                } else if !tag.is_empty() && a.sample.contains(&tag) {
                                    a.role = ChannelRole::Bridge;
                                }
                                if let Some(r) = rows.iter_mut().find(|r| r.channel == a.channel) {
                                    *r = a;
                                }
                            }
                            s.iso.set_lane(&plex, label.as_deref(), rows);
                            st.say(format!("{} annotated from {}", column_name(&cols[st.annotation_plex]), path.display()), Level::Ok);
                        }
                        Err(e) => st.say(format!("{}: {e}", path.display()), Level::Bad),
                    }
                }
            }
            if ui.button(if st.planner_open { "Close the planner" } else { "Plan a layout…" }).clicked() {
                st.planner_open = !st.planner_open;
            }
        });
    });
    for (level, text) in plex_checks(s, &cols, &channels, &labels) {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(match level {
                Level::Bad => "✖",
                Level::Warn => "⚠",
                Level::Info => "ℹ",
                Level::Ok => "✔",
            }).color(level_color(ui, level)));
            ui.label(RichText::new(&text).color(level_color(ui, level)));
            // one-click fixes
            if level == Level::Bad && text.contains("no bridge") && ui.small_button("Use a virtual reference").clicked() {
                s.iso.reference = Reference::Average;
            }
            if text.starts_with("Bridges are marked") && ui.small_button("Use the bridges as the reference").clicked() {
                s.iso.reference = Reference::Sample;
            }
        });
    }
    if st.planner_open {
        planner(ui, s, st, &channels, lanes_on);
    }
}

/// Apply `f` (the channel, its plex and lane) to each selected channel
/// (column by column, channel by channel), with the next free replicate of
/// `condition` when one is given
fn set_cells(
    s: &mut Settings,
    st: &mut DesignUi,
    cols: &[GridColumn],
    channels: &[String],
    f: impl Fn(&mut ChannelAnnotation, &str, Option<&str>, Option<u32>),
    condition: Option<&str>,
) {
    let cells: Vec<(usize, usize)> = st.cells.iter().copied().collect();
    let mut used: BTreeSet<u32> = BTreeSet::new();
    if let Some(cond) = condition {
        for (k, (plex, label)) in cols.iter().enumerate() {
            for (c, a) in s.iso.lane_of(plex, label.as_deref(), channels).iter().enumerate() {
                if a.condition == cond && !st.cells.contains(&(k, c)) {
                    if let Some(r) = design::parse_number(&a.replicate) {
                        used.insert(r);
                    }
                }
            }
        }
    }
    for (k, (plex, label)) in cols.iter().enumerate() {
        let mine: Vec<usize> = cells.iter().filter(|(kk, _)| *kk == k).map(|(_, c)| *c).collect();
        if mine.is_empty() {
            continue;
        }
        let mut rows = s.iso.lane_of(plex, label.as_deref(), channels);
        for c in mine {
            let rep = condition.map(|_| {
                let mut n = 1;
                while used.contains(&n) {
                    n += 1;
                }
                used.insert(n);
                n
            });
            f(&mut rows[c], plex, label.as_deref(), rep);
        }
        s.iso.set_lane(plex, label.as_deref(), rows);
    }
}

/// The first plex's layout in every plex (each lane in the same lane): its
/// conditions in the same channels, replicates numbered on
fn copy_layout(s: &mut Settings, plexes: &[String], lanes: &[Option<String>], channels: &[String]) {
    let firsts: Vec<Vec<ChannelAnnotation>> = lanes.iter().map(|l| s.iso.lane_of(&plexes[0], l.as_deref(), channels)).collect();
    let mut next: BTreeMap<String, u32> = BTreeMap::new();
    for a in firsts.iter().flatten() {
        if let (false, Some(r)) = (a.condition.is_empty(), design::parse_number(&a.replicate)) {
            let n = next.entry(a.condition.clone()).or_insert(0);
            *n = (*n).max(r);
        }
    }
    for plex in &plexes[1..] {
        for (label, first) in lanes.iter().zip(&firsts) {
        let rows: Vec<ChannelAnnotation> = first
            .iter()
            .map(|a| match a.role {
                ChannelRole::Bridge => ChannelAnnotation { channel: a.channel.clone(), sample: bridge_name(plex, label.as_deref()), role: ChannelRole::Bridge, ..Default::default() },
                ChannelRole::Empty => a.clone(),
                ChannelRole::Sample if a.is_unset(&plexes[0]) => ChannelAnnotation { channel: a.channel.clone(), sample: format!("{plex}_{}", a.channel), ..Default::default() },
                ChannelRole::Sample if !a.condition.is_empty() => {
                    let n = next.entry(a.condition.clone()).or_insert(0);
                    *n += 1;
                    ChannelAnnotation {
                        channel: a.channel.clone(),
                        sample: format!("{}_{n}", a.condition),
                        condition: a.condition.clone(),
                        replicate: n.to_string(),
                        role: ChannelRole::Sample,
                    }
                }
                ChannelRole::Sample => ChannelAnnotation { channel: a.channel.clone(), sample: format!("{}_{plex}", a.sample), ..Default::default() },
            })
            .collect();
        s.iso.set_lane(plex, label.as_deref(), rows);
        }
    }
}

/// What would stop the search, or make the normalization hide differences:
/// each column (a plex, or a SILAC label's lane of it) is normalized apart
fn plex_checks(s: &Settings, cols: &[GridColumn], channels: &[String], labels: &[String]) -> Vec<(Level, String)> {
    let mut out = Vec::new();
    let lanes = cols.iter().any(|(_, l)| l.is_some());
    let reference = s.iso.reference == Reference::Sample;
    let virtual_ref = !reference;
    let sl_irs = matches!(s.iso.normalization, NormChoice::All | NormChoice::One(Normalization::SlIrs));
    let counts = s.tmt.isobaric(&s.iso.reporter_mz).map(|i| i.subplexes()).unwrap_or_else(|| vec![channels.len()]);
    let tags = [s.iso.ref_tag.trim().to_string(), s.iso.ref_d_tag.trim().to_string()];
    let mut by_plex: Vec<BTreeSet<String>> = Vec::new();
    let mut marked = 0;
    for col in cols {
        let plex = &col.0;
        let name = column_name(col);
        let ann = s.iso.lane_of(plex, col.1.as_deref(), channels);
        let mut start = 0;
        for (sp, &count) in counts.iter().enumerate() {
            let part = &ann[start..(start + count).min(ann.len())];
            let explicit = part.iter().filter(|a| a.role == ChannelRole::Bridge).count();
            marked += explicit;
            let tagged = part.iter().filter(|a| !a.left_out() && !tags[sp.min(1)].is_empty() && a.sample.contains(tags[sp.min(1)].as_str())).count();
            let bridges = if explicit > 0 { explicit } else { tagged };
            if reference && bridges != 1 {
                let what = if counts.len() > 1 { format!(" (sub-plex {})", sp + 1) } else { String::new() };
                out.push((
                    Level::Bad,
                    match bridges {
                        0 => format!(
                            "{name}{what}: no bridge channel. With Define reference: Reference sample the search stops until each {} has exactly one: select its cell and mark it Bridge.",
                            if lanes { "plex's label" } else { "plex" }
                        ),
                        n => format!("{name}{what}: {n} bridge channels; a {} needs exactly one.", if lanes { "plex's label" } else { "plex" }),
                    },
                ));
            }
            start += count;
        }
        // channels without a sample where others have one named (a bridge or
        // empty channels alone leave the rest samples)
        let set = ann.iter().any(|a| a.role == ChannelRole::Sample && !a.left_out() && !a.is_unset(plex));
        let unset: Vec<&str> = ann.iter().filter(|a| a.is_unset(plex)).map(|a| a.channel.as_str()).collect();
        if set && !unset.is_empty() {
            let shown = if unset.len() > 6 { format!("{}, ... ({} channels)", unset[..6].join(", "), unset.len()) } else { unset.join(", ") };
            out.push((
                Level::Warn,
                format!(
                    "{name}: {shown} without a sample. Mark empty channels Empty, or they are reported as samples{}.",
                    if virtual_ref { " and their noise counts in the virtual reference" } else { "" }
                ),
            ));
        }
        let conditions: BTreeSet<String> = ann
            .iter()
            .filter(|a| a.role == ChannelRole::Sample && !a.left_out() && !a.is_unset(plex) && !a.condition.is_empty())
            .map(|a| a.condition.clone())
            .collect();
        by_plex.push(conditions);
    }
    if marked > 0 && virtual_ref {
        out.push((Level::Info, "Bridges are marked, but the reference is virtual (each plex's average): the bridge channels are reported as samples.".into()));
    }
    // one condition per plex (lane): plex and condition cannot be told apart
    let alone: Vec<usize> = (0..cols.len()).filter(|&k| by_plex[k].len() == 1).collect();
    let all_conditions: BTreeSet<&String> = by_plex.iter().flatten().collect();
    if cols.len() > 1 && all_conditions.len() > 1 && !alone.is_empty() {
        let names: Vec<String> = alone.iter().map(|&k| column_name(&cols[k])).collect();
        let which = match (alone.len() == cols.len(), lanes) {
            (true, false) => "Each plex holds one condition".to_string(),
            (true, true) => "Each plex's SILAC label holds one condition".to_string(),
            (false, _) => format!("{} hold(s) one condition only", names.join(", ")),
        };
        let (level, why) = if virtual_ref && sl_irs {
            (Level::Bad, "SL+IRS without a bridge scales every plex to the same level, which removes the differences between their conditions. Add a bridge to every plex, or spread each condition over the plexes.")
        } else if virtual_ref {
            (Level::Warn, "Ratios to each plex's average cannot show differences between their conditions; the abundances keep them only through the MS1 reference intensity. Spread the conditions over the plexes, or add a bridge.")
        } else {
            (Level::Info, "The bridge links the plexes, but plex and condition effects cannot be told apart.")
        };
        out.push((level, format!("{which}: {why}")));
    }
    // lanes of labels the search does not have
    let stray: BTreeSet<&str> =
        s.iso.plexes.iter().filter_map(|p| p.label.as_deref()).filter(|l| !labels.iter().any(|x| x == l)).collect();
    if !stray.is_empty() && !labels.is_empty() {
        out.push((
            Level::Warn,
            format!(
                "Channels are annotated for SILAC label(s) {}, which the search does not have ({}): they are not used.",
                stray.into_iter().collect::<Vec<_>>().join(", "),
                labels.join(", ")
            ),
        ));
    }
    if out.is_empty() && cols.iter().any(|(p, l)| s.iso.lane_of(p, l.as_deref(), channels).iter().any(|a| !a.is_unset(p))) {
        out.push((Level::Ok, "The layout holds. Conditions are labels only: no normalization step reads them.".into()));
    }
    out
}

/// The plex layout planner: conditions and their numbers of samples in, a
/// balanced layout with bridges out
fn planner(ui: &mut Ui, s: &mut Settings, st: &mut DesignUi, channels: &[String], lanes: bool) {
    egui::Frame::group(ui.style()).show(ui, |ui| {
        ui.label(theme::bold("Plan a layout"));
        note(
            ui,
            "As few plexes as the samples need; each condition spread over the plexes as evenly as can be and moved to \
             other channels from plex to plex; the bridge in the same channel of every plex; channels left over are empty.",
        );
        if lanes {
            note(ui, "A sample per SILAC label: the plan is each plex's, and each label's lane takes it as <sample>_<label> (the plexes' own lanes are replaced).");
        }
        let mut remove = None;
        egui::Grid::new("design_plan_rows").spacing([10.0, 4.0]).show(ui, |ui| {
            for (i, (name, n)) in st.plan_rows.iter_mut().enumerate() {
                ui.add(TextEdit::singleline(name).hint_text("Condition").desired_width(140.0));
                ui.add(egui::DragValue::new(n).range(1..=1000).suffix(" samples"));
                if ui.small_button("✖").clicked() {
                    remove = Some(i);
                }
                ui.end_row();
            }
        });
        if let Some(i) = remove {
            st.plan_rows.remove(i);
        }
        if ui.button("Add a condition").clicked() {
            st.plan_rows.push((format!("Condition{}", st.plan_rows.len() + 1), 3));
        }
        let last = channels.len().saturating_sub(1);
        let bridge = st.plan_bridge.filter(|&b| b < channels.len()).unwrap_or(last);
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut st.plan_bridge_on, "a bridge in every plex, channel");
            ComboBox::from_id_salt("design_plan_bridge").selected_text(channels[bridge].clone()).show_ui(ui, |ui| {
                for (c, ch) in channels.iter().enumerate() {
                    if ui.selectable_label(c == bridge, ch).clicked() {
                        st.plan_bridge = Some(c);
                    }
                }
            });
            ui.label(RichText::new("left empty").color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.plan_reserved).hint_text("e.g. 126").desired_width(110.0)).on_hover_text("Channels to keep free (a carrier, or channels with impurity overlap), separated by commas");
            ui.label(RichText::new("plexes named").color(theme::muted(ui)));
            ui.add(TextEdit::singleline(&mut st.plan_prefix).desired_width(40.0));
        });
        let reserved: BTreeSet<usize> =
            st.plan_reserved.split([',', ' ', ';']).filter(|x| !x.is_empty()).filter_map(|x| channels.iter().position(|c| c.eq_ignore_ascii_case(x.trim()))).collect();
        let input = design::PlanInput {
            conditions: st.plan_rows.clone(),
            channels: channels.to_vec(),
            bridge: st.plan_bridge_on.then_some(bridge),
            reserved,
            prefix: if st.plan_prefix.trim().is_empty() { "P".into() } else { st.plan_prefix.trim().to_string() },
        };
        match design::plan_layout(&input) {
            Err(e) => {
                ui.label(RichText::new(e).color(theme::status_of(ui).warn));
            }
            Ok(plan) => {
                for p in &plan {
                    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
                    for a in p.channels.iter().filter(|a| a.role == ChannelRole::Sample) {
                        *counts.entry(a.condition.as_str()).or_default() += 1;
                    }
                    let empty = p.channels.iter().filter(|a| a.role == ChannelRole::Empty).count();
                    let text: Vec<String> = counts.iter().map(|(c, n)| format!("{c} {n}")).collect();
                    ui.label(format!(
                        "{}: {}{}{}",
                        p.plex,
                        text.join(", "),
                        if st.plan_bridge_on { format!(", bridge {}", channels[bridge]) } else { String::new() },
                        if empty > 0 { format!(", {empty} empty") } else { String::new() }
                    ));
                }
                ui.horizontal_wrapped(|ui| {
                    if st.plan_bridge_on {
                        ui.checkbox(&mut st.plan_reference, "use the bridges as the reference (Define reference: Reference sample)");
                    }
                    if ui.button(format!("Apply: {} plex(es)", plan.len())).on_hover_text("Replaces the channels of these plexes; assign the runs to the plexes in the table above (Plex)").clicked() {
                        st.checkpoint(s);
                        for p in plan {
                            s.iso.plexes.retain(|x| x.plex != p.plex);
                            s.iso.plexes.push(p);
                        }
                        if st.plan_bridge_on && st.plan_reference {
                            s.iso.reference = Reference::Sample;
                        }
                        st.say("Layout applied: give the runs their plexes (select them, Plex, Set)", Level::Ok);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Key, Modifiers, PointerButton};
    use egui_kittest::kittest::Queryable;
    use egui_kittest::Harness;

    /// The settings, the tab's state, and whether the fonts are in
    type State = (Settings, DesignUi, bool);

    fn runs(n: usize) -> Settings {
        let mut s = Settings::default();
        s.lfq = true;
        s.spectra = (1..=n).map(|i| format!("C:/data/20261212_tims_{}_{i}.d", if i % 2 == 0 { "KO" } else { "WT" })).collect();
        s
    }

    fn harness(s: Settings) -> Harness<'static, State> {
        let mut h = Harness::builder()
            .with_size(egui::vec2(1200.0, 1600.0))
            .build_ui_state(
                |ui, state: &mut State| {
                    // XNova's fonts (bold) take effect on the next frame
                    if !state.2 {
                        theme::install(ui.ctx(), true);
                        state.2 = true;
                        return;
                    }
                    design_tab(ui, &mut state.0, &mut state.1)
                },
                (s, DesignUi::default(), false),
            );
        h.run_steps(3);
        h
    }

    fn center(h: &Harness<'_, State>, label: &str) -> egui::Pos2 {
        let r = h.get_by_label(label).bounding_box().expect("drawn");
        egui::pos2(((r.x0 + r.x1) / 2.0) as f32, ((r.y0 + r.y1) / 2.0) as f32)
    }

    fn press(h: &mut Harness<'_, State>, pos: egui::Pos2, pressed: bool, modifiers: Modifiers) {
        h.input_mut().events.push(egui::Event::PointerButton { pos, button: PointerButton::Primary, pressed, modifiers });
        h.step();
    }

    fn click_at(h: &mut Harness<'_, State>, pos: egui::Pos2, modifiers: Modifiers) {
        h.input_mut().modifiers = modifiers;
        h.input_mut().events.push(egui::Event::PointerMoved(pos));
        h.step();
        press(h, pos, true, modifiers);
        press(h, pos, false, modifiers);
        h.input_mut().modifiers = Modifiers::NONE;
        h.run_steps(2);
    }

    fn drag(h: &mut Harness<'_, State>, from: egui::Pos2, to: egui::Pos2) {
        h.input_mut().events.push(egui::Event::PointerMoved(from));
        h.step();
        press(h, from, true, Modifiers::NONE);
        for i in 1..=8 {
            let p = from + (to - from) * (i as f32 / 8.0);
            h.input_mut().events.push(egui::Event::PointerMoved(p));
            h.step();
        }
        press(h, to, false, Modifiers::NONE);
        h.run_steps(2);
    }

    fn selected(h: &Harness<'_, State>) -> Vec<String> {
        h.state().1.selected.iter().cloned().collect()
    }

    fn name(i: usize) -> String {
        format!("20261212_tims_{}_{i}.d", if i % 2 == 0 { "KO" } else { "WT" })
    }

    #[test]
    fn runs_are_selected_by_click_shift_ctrl_and_drag() {
        let mut h = harness(runs(8));
        let p = center(&h, &name(2));
        click_at(&mut h, p, Modifiers::NONE);
        assert_eq!(selected(&h), [name(2)]);
        // Shift extends from the run clicked before
        let p = center(&h, &name(4));
        click_at(&mut h, p, Modifiers::SHIFT);
        assert_eq!(selected(&h).len(), 3, "{:?}", selected(&h));
        // Ctrl adds one, and takes it away again
        let p = center(&h, &name(7));
        click_at(&mut h, p, Modifiers::COMMAND);
        assert!(selected(&h).contains(&name(7)));
        let p = center(&h, &name(7));
        click_at(&mut h, p, Modifiers::COMMAND);
        assert!(!selected(&h).contains(&name(7)));
        // a drag selects the runs it passes
        let (a, b) = (center(&h, &name(5)), center(&h, &name(8)));
        drag(&mut h, a, b);
        let mut want = vec![name(5), name(6), name(7), name(8)];
        want.sort();
        assert_eq!(selected(&h), want);
    }

    #[test]
    fn conditions_are_set_undone_redone_and_reset() {
        let mut h = harness(runs(4));
        h.get_by_label("Select all").click();
        h.run_steps(2);
        h.state_mut().1.condition = "WT".into();
        h.get_all_by_label("Set").next().expect("the condition's Set").click();
        h.run_steps(3);
        let reps: Vec<Option<u32>> = (1..=4).map(|i| h.state().0.design.get(&name(i)).bio_rep).collect();
        assert_eq!(reps, [Some(1), Some(2), Some(3), Some(4)]);
        // Ctrl+Z, Ctrl+Y
        h.press_key_modifiers(Modifiers::COMMAND, Key::Z);
        h.run_steps(2);
        assert!(h.state().0.design.runs.is_empty(), "undone");
        h.press_key_modifiers(Modifiers::COMMAND, Key::Y);
        h.run_steps(2);
        assert_eq!(h.state().0.design.conditions(&(1..=4).map(name).collect::<Vec<_>>()), [("WT".to_string(), 4)]);
        // Reset asks twice; Undo brings the design back
        h.get_by_label("Reset").click();
        h.run_steps(2);
        assert!(!h.state().0.design.runs.is_empty(), "armed only");
        h.get_by_label("Reset: click again").click();
        h.run_steps(2);
        assert!(h.state().0.design.runs.is_empty(), "reset");
        h.get_by_label("Undo").click();
        h.run_steps(2);
        assert_eq!(h.state().0.design.runs.len(), 4, "the reset undone");
    }

    #[test]
    fn a_token_picked_sets_the_condition_of_the_selected_runs() {
        let mut h = harness(runs(6));
        h.state_mut().1.selected = [2, 4, 6].iter().map(|&i| name(i)).collect();
        h.run_steps(2);
        // the first selected run's tokens: 20261212, tims, KO, 2
        h.get_by_label("KO").click();
        h.run_steps(2);
        assert_eq!(h.state().1.picked, [2]);
        h.get_by_label("Apply").click();
        h.run_steps(2);
        let d = &h.state().0.design;
        assert_eq!([d.get(&name(2)).bio_rep, d.get(&name(4)).bio_rep, d.get(&name(6)).bio_rep], [Some(1), Some(2), Some(3)]);
        assert_eq!(d.get(&name(6)).condition, "KO");
        assert!(d.get(&name(1)).condition.is_empty());
    }

    fn fractionated_runs() -> Settings {
        let mut s = Settings::default();
        s.lfq = true;
        for sample in ["A", "B"] {
            for f in 1..=3 {
                s.spectra.push(format!("C:/data/2026_{sample}_F0{f}.raw"));
            }
        }
        s
    }

    #[test]
    fn fractions_of_one_sample_and_the_hint_for_runs_named_as_fractions() {
        let mut h = harness(fractionated_runs());
        let a: Vec<String> = (1..=3).map(|f| format!("2026_A_F0{f}.raw")).collect();
        // a condition set on runs named as fractions: a sample each, and a hint
        h.state_mut().1.selected = a.iter().cloned().collect();
        h.state_mut().1.condition = "Ctrl".into();
        h.get_all_by_label("Set").next().expect("the condition's Set").click();
        h.run_steps(2);
        assert_eq!(h.state().0.design.samples_of(&a, "Ctrl"), (3, 1));
        let (message, level) = h.state().1.message.clone().expect("a message");
        assert_eq!(level, Level::Warn);
        assert!(message.contains("Fractions of one sample"), "{message}");
        // Fractions of one sample: one sample of three fractions
        h.get_by_label("Fractions of one sample").click();
        h.run_steps(2);
        assert_eq!(h.state().0.design.samples_of(&a, "Ctrl"), (1, 3));
        assert_eq!(h.state().0.design.get(&a[2]).fraction, Some(3));
    }

    #[test]
    fn a_regular_expression_fills_several_fields() {
        let mut d = Design::default();
        let rows = vec![
            ("a".to_string(), vec![(Field::Condition, "KO".to_string()), (Field::BioRep, "3".to_string())]),
            ("b".to_string(), vec![(Field::Condition, "KO".to_string()), (Field::BioRep, "x".to_string())]),
        ];
        // a replicate group: replicates as found; a value that is no number refused
        assert_eq!(apply_fields(&mut d, &rows), 1);
        assert_eq!(d.get("a").bio_rep, Some(3));
        // no replicate group: numbered as they join
        let mut e = Design::default();
        let rows = vec![("a".to_string(), vec![(Field::Condition, "KO".to_string())]), ("b".to_string(), vec![(Field::Condition, "KO".to_string())])];
        apply_fields(&mut e, &rows);
        assert_eq!((e.get("a").bio_rep, e.get("b").bio_rep), (Some(1), Some(2)));
    }

    fn tmt(plexes: usize) -> Settings {
        let mut s = Settings::default();
        s.tmt = Tmt::Tmt10;
        for p in 1..=plexes {
            let f = format!("P{p}_F1.raw");
            s.spectra.push(format!("C:/tmt/{f}"));
            s.design.row_mut(&f).plex = format!("P{p}");
        }
        s
    }

    #[test]
    fn channel_cells_take_conditions_bridges_and_empty_roles() {
        let mut h = harness(tmt(2));
        // the bridge: 131N in both plexes
        h.get_by_label("P1 131N").click();
        h.run_steps(2);
        let p = center(&h, "P2 131N");
        click_at(&mut h, p, Modifiers::COMMAND);
        assert_eq!(h.state().1.cells.len(), 2);
        h.get_by_label("Bridge").click();
        h.run_steps(2);
        let channels = h.state().0.tmt.channels(&[]);
        let iso = &h.state().0.iso;
        assert_eq!(iso.channels_of("P2", &channels)[9].role, ChannelRole::Bridge);
        // a drag over a rectangle of cells, then a condition numbered over the plexes
        let (a, b) = (center(&h, "P1 126"), center(&h, "P2 127C"));
        drag(&mut h, a, b);
        assert_eq!(h.state().1.cells.len(), 6);
        h.state_mut().1.cell_condition = "Ctrl".into();
        h.get_all_by_label("Set").last().expect("the channels' Set").click();
        h.run_steps(2);
        let p2 = h.state().0.iso.channels_of("P2", &channels);
        assert_eq!((p2[0].sample.as_str(), p2[2].sample.as_str()), ("Ctrl_4", "Ctrl_6"));
    }

    #[test]
    fn the_checks_find_missing_bridges_and_confounded_plexes() {
        let mut s = tmt(2);
        let channels = s.tmt.channels(&[]);
        // a bridge in P1 only, with Reference sample
        s.iso.reference = Reference::Sample;
        let mut p1 = s.iso.channels_of("P1", &channels);
        p1[9].role = ChannelRole::Bridge;
        for a in p1.iter_mut().take(9) {
            a.condition = "Ctrl".into();
        }
        s.iso.set_channels("P1", p1);
        let mut p2 = s.iso.channels_of("P2", &channels);
        for a in p2.iter_mut().take(9) {
            a.condition = "KO".into();
        }
        s.iso.set_channels("P2", p2);
        let plexes: Vec<GridColumn> = vec![("P1".to_string(), None), ("P2".to_string(), None)];
        let checks = plex_checks(&s, &plexes, &channels, &[]);
        assert!(checks.iter().any(|(l, t)| *l == Level::Bad && t.starts_with("P2: no bridge")), "{checks:?}");
        // a virtual reference with SL+IRS: one condition per plex hides them
        s.iso.reference = Reference::Average;
        s.iso.normalization = NormChoice::One(Normalization::SlIrs);
        let checks = plex_checks(&s, &plexes, &channels, &[]);
        assert!(checks.iter().any(|(l, t)| *l == Level::Bad && t.contains("removes the differences")), "{checks:?}");
        // MD: a warning, not an error
        s.iso.normalization = NormChoice::One(Normalization::Md);
        let checks = plex_checks(&s, &plexes, &channels, &[]);
        assert!(checks.iter().any(|(l, t)| *l == Level::Warn && t.contains("Each plex holds one condition")), "{checks:?}");
    }

    #[test]
    fn copying_a_layout_numbers_replicates_on() {
        let mut s = tmt(3);
        let channels = s.tmt.channels(&[]);
        let mut p1 = s.iso.channels_of("P1", &channels);
        for (i, a) in p1.iter_mut().enumerate().take(4) {
            a.condition = if i % 2 == 0 { "A".into() } else { "B".into() };
            a.replicate = (i / 2 + 1).to_string();
            a.sample = format!("{}_{}", a.condition, a.replicate);
        }
        p1[9].role = ChannelRole::Bridge;
        s.iso.set_channels("P1", p1);
        let plexes = vec!["P1".to_string(), "P2".to_string(), "P3".to_string()];
        copy_layout(&mut s, &plexes, &[None], &channels);
        let p3 = s.iso.channels_of("P3", &channels);
        assert_eq!((p3[0].sample.as_str(), p3[1].sample.as_str()), ("A_5", "B_5"));
        assert_eq!(p3[9].role, ChannelRole::Bridge);
        assert_eq!(p3[9].sample, "Bridge_P3");
    }

    #[test]
    fn label_swaps_are_set_swapped_and_said() {
        let mut s = Settings::default();
        s.labels.enabled = true;
        s.labels.set(crate::settings::LabelPreset::SilacDuplex);
        for f in ["fwd_1.raw", "fwd_2.raw", "rev_1.raw"] {
            s.spectra.push(format!("C:/silac/{f}"));
        }
        assert_eq!(label_names(&s), ["light", "heavy"]);
        let mut h = harness(s);
        h.state_mut().1.selected = ["fwd_1.raw".to_string(), "fwd_2.raw".to_string()].into();
        h.state_mut().1.label_text = vec!["C3".into(), "C3b".into()];
        h.run_steps(2);
        h.get_by_label("Set labels").click();
        h.run_steps(2);
        // the reverse mixture: the same, then swapped
        h.state_mut().1.selected = ["rev_1.raw".to_string()].into();
        h.run_steps(2);
        h.get_by_label("Set labels").click();
        h.run_steps(2);
        h.get_by_label("Swap light and heavy").click();
        h.run_steps(2);
        let d = &h.state().0.design;
        assert_eq!(d.get("fwd_2.raw").labels.get("heavy").map(String::as_str), Some("C3b"));
        let rev = d.get("rev_1.raw").labels;
        assert_eq!((rev["light"].as_str(), rev["heavy"].as_str()), ("C3b", "C3"));
        // each run a sample of its own: two forward, one swapped
        assert!(h.query_by_label_contains("C3b over C3: 3 sample(s), 1 with the labels swapped (rev_1)").is_some());
        // the reference: C3b (swapped still means against the first sample)
        h.state_mut().0.reference_condition = "C3b".into();
        h.run_steps(2);
        assert!(h.query_by_label_contains("C3 over C3b: 3 sample(s), 1 with the labels swapped (rev_1)").is_some());
        // without labelling, no labels column or panel
        h.state_mut().0.labels.enabled = false;
        h.run_steps(2);
        assert!(h.query_by_label_contains("Swap light and heavy").is_none());
    }

    #[test]
    fn a_sample_per_silac_label_gives_each_label_a_lane() {
        let mut s = tmt(2);
        s.labels.enabled = true;
        s.labels.set(crate::settings::LabelPreset::SilacDuplex);
        let labels = hyperplex_labels(&s);
        assert_eq!(labels, vec!["light".to_string(), "heavy".to_string()]);
        let channels = s.tmt.channels(&[]);
        let mut p1 = s.iso.channels_of("P1", &channels);
        p1[0] = ChannelAnnotation { channel: "126".into(), sample: "WT_1".into(), condition: "WT".into(), replicate: "1".into(), ..Default::default() };
        s.iso.set_channels("P1", p1);
        assert!(summary(&s).contains("hyperplexed: 2 SILAC labels"), "{}", summary(&s));
        let mut h = harness(s);
        h.get_by_label("A sample per SILAC label").click();
        h.run_steps(2);
        assert!(h.state().1.lanes && h.state().0.iso.has_lanes());
        // each label's lane: the plex's samples as reported for the label
        assert_eq!(h.state().0.iso.lane_of("P1", Some("heavy"), &channels)[0].sample, "WT_1_heavy");
        // heavy 127N of both plexes: KO, numbered over them
        h.get_by_label("P1 heavy 127N").click();
        h.run_steps(2);
        let p = center(&h, "P2 heavy 127N");
        click_at(&mut h, p, Modifiers::COMMAND);
        h.state_mut().1.cell_condition = "KO".into();
        h.get_all_by_label("Set").last().expect("the channels' Set").click();
        h.run_steps(2);
        let iso = &h.state().0.iso;
        assert_eq!(iso.lane_of("P2", Some("heavy"), &channels)[1].sample, "KO_2");
        assert!(iso.lane_of("P2", Some("light"), &channels)[1].is_unset("P2"));
        // each lane needs its own bridge
        let mut s = h.state().0.clone();
        s.iso.reference = Reference::Sample;
        let mut light = s.iso.lane_of("P1", Some("light"), &channels);
        light[9].role = ChannelRole::Bridge;
        s.iso.set_lane("P1", Some("light"), light);
        let cols: Vec<GridColumn> =
            ["P1", "P2"].iter().flat_map(|p| labels.iter().map(move |l| (p.to_string(), Some(l.clone())))).collect();
        let checks = plex_checks(&s, &cols, &channels, &labels);
        assert!(checks.iter().any(|(l, t)| *l == Level::Bad && t.starts_with("P1 heavy: no bridge")), "{checks:?}");
        assert!(!checks.iter().any(|(_, t)| t.starts_with("P1 light: no bridge")), "{checks:?}");
        // off again: the light lanes' samples, the plexes' own
        h.get_by_label("A sample per SILAC label").click();
        h.run_steps(2);
        let iso = &h.state().0.iso;
        assert!(!iso.has_lanes() && !h.state().1.lanes);
        assert_eq!(iso.channels_of("P1", &channels)[0].sample, "WT_1");
    }
}
