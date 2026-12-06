//! New XNova versions. When sage-gui starts, at most once a day, it asks
//! GitHub for XNova's latest release, if the user said yes, and shows a newer
//! one next to the version number at the right end of the toolbar.
//!
//! * **The one request:** `GET https://api.github.com/repos/xLinkKnight/XNova/releases/latest`
//!   over HTTPS, with `User-Agent: XNova/<version> (sage-gui)` and
//!   `Accept: application/vnd.github+json` (ureq adds `Host` and
//!   `Accept-Encoding: gzip`), through a proxy only when `ALL_PROXY`,
//!   `HTTPS_PROXY` or `HTTP_PROXY` names one, following no redirect. Nothing
//!   is downloaded. The release page opens in the web browser only when the
//!   user clicks its button, and its address is built from the version, never
//!   taken from the answer.
//! * **The choice:** the first start of a version with no choice for it shows
//!   a dialog: check, or don't check while this version is used. Nothing is
//!   asked before its OK. "Don't check" holds for the version it was chosen
//!   in: the next version asks again, with it preselected. "Check" carries
//!   over. The same two radio buttons are on the Files tab (Programs) and in
//!   the notice.
//! * **Kept** in `%APPDATA%\sage-gui\update-check.json` (the choice, the last
//!   attempt, the latest release seen), apart from state.json, which every
//!   sage-gui window rewrites from memory when a search starts and when it
//!   closes. A failed attempt counts for the day too.

use crate::theme;
use eframe::egui::{self, Response, RichText, Ui};
use serde::{Deserialize, Serialize};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

/// The one address asked: XNova's latest release on GitHub (drafts and
/// pre-releases are never the latest)
pub const LATEST_URL: &str = "https://api.github.com/repos/xLinkKnight/XNova/releases/latest";

/// A release's page on GitHub, followed by its tag
const RELEASE_PAGE: &str = "https://github.com/xLinkKnight/XNova/releases/tag/";

/// This program's version
pub const OWN: &str = env!("CARGO_PKG_VERSION");

/// Who asks (GitHub's API refuses requests without a User-Agent)
const USER_AGENT: &str = concat!("XNova/", env!("CARGO_PKG_VERSION"), " (sage-gui)");

/// At most one attempt a day
const DAY: u64 = 24 * 60 * 60;

/// GitHub answers within a second; a network that does not answer is given up
/// on after this
const TIMEOUT: Duration = Duration::from_secs(10);

/// An answer is about 12 kB: more than this is not one
const MAX_ANSWER: u64 = 1 << 20;

/// The notes' first paragraph, in the notice, is cut at this many characters
const SUMMARY_CHARS: usize = 600;

/// A version as numbers, so that 2.1.10 comes after 2.1.9 (as text it would
/// not): "2.1.10" or "v2.1.10", one to three numbers (missing ones are 0) and
/// nothing else, so that pre-releases ("v2.6.0-beta") and odd tags are no
/// version at all
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Version([u64; 3]);

impl Version {
    pub fn parse(text: &str) -> Option<Version> {
        let numbers = text.strip_prefix('v').or_else(|| text.strip_prefix('V')).unwrap_or(text);
        let mut parts = [0u64; 3];
        for (i, part) in numbers.split('.').enumerate() {
            if i == 3 || part.is_empty() || part.len() > 9 || !part.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            parts[i] = part.parse().ok()?;
        }
        Some(Version(parts))
    }
}

impl std::fmt::Display for Version {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let [major, minor, patch] = self.0;
        write!(f, "{major}.{minor}.{patch}")
    }
}

/// What update-check.json keeps
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Saved {
    /// The last choice, made in any version: true = check
    #[serde(skip_serializing_if = "Option::is_none")]
    pub check: Option<bool>,
    /// The versions in which the user chose not to check
    pub off_in: Vec<String>,
    /// When the last attempt was made (seconds since 1970), answered or not
    #[serde(skip_serializing_if = "Option::is_none")]
    pub last_attempt: Option<u64>,
    /// The latest release the last answer named
    #[serde(skip_serializing_if = "Option::is_none")]
    pub latest: Option<Release>,
    /// Why the last attempt failed, if it did
    #[serde(skip_serializing_if = "Option::is_none")]
    pub last_error: Option<String>,
}

/// A release, as the notice shows it
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Release {
    /// Its tag, a version ("v2.5.0")
    pub tag: String,
    /// The first paragraph of its notes, as plain text
    pub summary: String,
}

impl Release {
    /// Its page on GitHub, built from its tag (shown only once the tag is a
    /// version: digits and dots)
    pub fn page(&self) -> String {
        format!("{RELEASE_PAGE}{}", self.tag)
    }
}

/// Where a version stands, from what was kept
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Standing {
    /// No choice for this version yet: ask, with Check preselected or not
    Ask { check: bool },
    /// Check: chosen in this version, or carried over from another one
    Check,
    /// Don't check: chosen in this version
    Off,
}

impl Saved {
    pub fn standing(&self, version: &str) -> Standing {
        if self.off_in.iter().any(|v| v == version) {
            return Standing::Off;
        }
        match self.check {
            Some(true) => Standing::Check,
            // "Don't check" was chosen in another version: ask again, with it preselected
            Some(false) => Standing::Ask { check: false },
            None => Standing::Ask { check: true },
        }
    }

    pub fn choose(&mut self, version: &str, check: bool) {
        self.check = Some(check);
        self.off_in.retain(|v| v != version);
        if !check {
            self.off_in.push(version.to_string());
        }
    }

    /// A day has passed since the last attempt (or the clock went back)
    pub fn due(&self, now: u64) -> bool {
        self.last_attempt.is_none_or(|last| now < last || now - last >= DAY)
    }

    /// The latest release kept, when it is newer than `own`
    pub fn newer_than(&self, own: &str) -> Option<(Version, &Release)> {
        let own = Version::parse(own)?;
        let latest = self.latest.as_ref()?;
        let version = Version::parse(&latest.tag)?;
        (version > own).then_some((version, latest))
    }
}

/// What was kept (nothing yet, or a file that cannot be read: nothing)
fn load(path: &Path) -> Saved {
    std::fs::read_to_string(path).ok().and_then(|text| serde_json::from_str(&text).ok()).unwrap_or_default()
}

/// Written through a temporary file, so that no reader sees half of it
fn save(path: &Path, saved: &Saved) -> std::io::Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let text = serde_json::to_string_pretty(saved).map_err(std::io::Error::other)?;
    let temporary = path.with_extension(format!("json.{}.tmp", std::process::id()));
    std::fs::write(&temporary, text)?;
    std::fs::rename(&temporary, path).inspect_err(|_| {
        let _ = std::fs::remove_file(&temporary);
    })
}

/// Change the file as it is now (another window may have written it since)
fn change(path: &Path, change: impl FnOnce(&mut Saved)) -> Saved {
    let mut saved = load(path);
    change(&mut saved);
    let _ = save(path, &saved);
    saved
}

fn now() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs())
}

/// Ask GitHub for the latest release: the one request (see the top of this file)
pub fn fetch(url: &str) -> Result<Release, String> {
    let agent = ureq::AgentBuilder::new()
        .timeout(TIMEOUT)
        .redirects(0)
        .try_proxy_from_env(true)
        .user_agent(USER_AGENT)
        .build();
    let response = agent.get(url).set("Accept", "application/vnd.github+json").call().map_err(|e| match e {
        ureq::Error::Status(code, _) => format!("GitHub answered {code}"),
        e => format!("GitHub could not be reached: {e}"),
    })?;
    if response.status() != 200 {
        return Err(format!("GitHub answered {}", response.status()));
    }
    let mut text = String::new();
    response
        .into_reader()
        .take(MAX_ANSWER)
        .read_to_string(&mut text)
        .map_err(|e| format!("GitHub's answer could not be read: {e}"))?;
    parse_release(&text)
}

/// The release an answer names. Its tag must be a version; drafts and
/// pre-releases are not releases to tell about.
pub fn parse_release(text: &str) -> Result<Release, String> {
    let answer: serde_json::Value =
        serde_json::from_str(text).map_err(|_| "GitHub's answer is not JSON".to_string())?;
    if answer["draft"] == true || answer["prerelease"] == true {
        return Err("GitHub's latest release is a draft or a pre-release".into());
    }
    let tag = answer["tag_name"].as_str().ok_or("GitHub's answer names no release")?;
    if Version::parse(tag).is_none() {
        return Err(format!("GitHub's latest release has a tag that is not a version: {}", clip(tag, 40)));
    }
    Ok(Release { tag: tag.to_string(), summary: summary(answer["body"].as_str().unwrap_or("")) })
}

/// The first paragraph of release notes that is not a heading, as plain text
/// (Markdown's ** and ` marks dropped, lines joined), cut at SUMMARY_CHARS
pub fn summary(notes: &str) -> String {
    let notes = notes.replace("\r\n", "\n");
    let paragraph = notes.split("\n\n").map(str::trim).find(|p| !p.is_empty() && !p.starts_with('#')).unwrap_or("");
    let plain: String = paragraph
        .replace("**", "")
        .replace('`', "")
        .chars()
        .filter(|c| !c.is_control() || c.is_whitespace())
        .collect();
    clip(&plain.split_whitespace().collect::<Vec<_>>().join(" "), SUMMARY_CHARS)
}

/// At most `n` characters, cut after a word, with … when cut
fn clip(text: &str, n: usize) -> String {
    if text.chars().count() <= n {
        return text.to_string();
    }
    let head: String = text.chars().take(n).collect();
    let words = head.rfind(' ').map_or(head.as_str(), |i| &head[..i]);
    format!("{}…", words.trim_end_matches(|c: char| matches!(c, ',' | ';' | ':' | ' ')))
}

/// The two radio buttons of the choice (in the dialog, the notice and on the
/// Files tab)
pub fn radios(ui: &mut Ui, check: &mut bool, own: &str) -> Response {
    let yes = ui.radio_value(check, true, "Check for new versions");
    let no = ui.radio_value(check, false, format!("Don't check for new versions while I use XNova {own}"));
    yes | no
}

/// This run's check: what was kept, the dialog, the answer on its way
pub struct Updates {
    /// update-check.json; none while testing, so that tests neither ask GitHub
    /// nor read the user's choice
    path: Option<PathBuf>,
    url: String,
    /// This program's version (another one in tests)
    own: String,
    pub saved: Saved,
    /// The first-start dialog is up, with this radio button picked (true = check)
    pub asking: Option<bool>,
    /// Looked at once this run, whether it asked or not
    started: bool,
    answer: Option<Receiver<Result<Release, String>>>,
    /// The notice, opened from the toolbar
    pub notice_open: bool,
}

impl Updates {
    /// The user's choice, kept in %APPDATA%\sage-gui
    pub fn load() -> Updates {
        #[cfg(not(test))]
        let path = std::env::var_os("APPDATA")
            .or_else(|| std::env::var_os("HOME"))
            .map(|base| PathBuf::from(base).join("sage-gui").join("update-check.json"));
        #[cfg(test)]
        let path: Option<PathBuf> = None;
        Updates::at(path, LATEST_URL, OWN)
    }

    /// The choice kept at `path` (none: never asks), asking `url`, for version `own`
    pub fn at(path: Option<PathBuf>, url: &str, own: &str) -> Updates {
        let saved = path.as_deref().map(load).unwrap_or_default();
        let asking = match saved.standing(own) {
            Standing::Ask { check } if path.is_some() => Some(check),
            _ => None,
        };
        Updates {
            path,
            url: url.to_string(),
            own: own.to_string(),
            saved,
            asking,
            started: false,
            answer: None,
            notice_open: false,
        }
    }

    pub fn own(&self) -> &str {
        &self.own
    }

    /// Whether this version checks, for the radio buttons
    pub fn checking(&self) -> bool {
        match self.saved.standing(&self.own) {
            Standing::Check => true,
            Standing::Off => false,
            Standing::Ask { check } => self.asking.unwrap_or(check),
        }
    }

    /// The user's choice for this version: the dialog's OK, or a radio button
    pub fn choose(&mut self, check: bool) {
        let own = self.own.clone();
        match &self.path {
            Some(path) => self.saved = change(path, |s| s.choose(&own, check)),
            None => self.saved.choose(&own, check),
        }
        self.asking = None;
    }

    /// Once a run, after the choice: ask GitHub if this version checks and a
    /// day has passed since the last attempt. The attempt is kept before it is
    /// made, so a failed one counts too; the answer comes on a thread of its
    /// own, which wakes the window.
    pub fn start(&mut self, ctx: &egui::Context) {
        if self.started || self.asking.is_some() {
            return;
        }
        self.started = true;
        let Some(path) = self.path.clone() else { return };
        // as the file is now: another window may have asked since this one started
        self.saved = load(&path);
        let now = now();
        if self.saved.standing(&self.own) != Standing::Check || !self.saved.due(now) {
            return;
        }
        self.saved = change(&path, |s| s.last_attempt = Some(now));
        let (sender, receiver) = channel();
        let url = self.url.clone();
        let ctx = ctx.clone();
        let spawned = std::thread::Builder::new().name("new-version-check".into()).spawn(move || {
            let _ = sender.send(fetch(&url));
            ctx.request_repaint();
        });
        if spawned.is_ok() {
            self.answer = Some(receiver);
        }
    }

    /// Keep the answer once it has come: the release it names, or why it failed
    pub fn poll(&mut self) {
        let Some(receiver) = &self.answer else { return };
        let answer = match receiver.try_recv() {
            Ok(answer) => answer,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => Err("the check stopped".to_string()),
        };
        self.answer = None;
        if let Some(path) = &self.path {
            self.saved = change(path, |s| match answer {
                Ok(release) => {
                    s.latest = Some(release);
                    s.last_error = None;
                }
                Err(e) => s.last_error = Some(e),
            });
        }
    }

    /// The newer release to tell about, while this version checks
    pub fn newer(&self) -> Option<(Version, &Release)> {
        if self.saved.standing(&self.own) != Standing::Check {
            return None;
        }
        self.saved.newer_than(&self.own)
    }

    /// The choice on the Files tab, under Programs (on one line, like the row
    /// above it)
    pub fn choice_ui(&mut self, ui: &mut Ui) -> Response {
        let mut check = self.checking();
        let response = radios(ui, &mut check, &self.own);
        if response.changed() {
            self.choose(check);
        }
        response
    }

    /// The first-start dialog: the choice, and OK. Nothing is asked before OK;
    /// closed another way (Escape, a click beside it), it comes back at the
    /// next start.
    pub fn dialog(&mut self, ctx: &egui::Context) {
        let Some(mut check) = self.asking else { return };
        let own = self.own.clone();
        let modal = egui::Modal::new(egui::Id::new("new-version-choice")).show(ctx, |ui| {
            ui.set_width(470.0);
            theme::section(ui, "New XNova versions");
            ui.label(
                "XNova can look for a new version when sage-gui starts, at most once a day. \
                 It sends one request to api.github.com with XNova's version number, and \
                 nothing about your searches or files.",
            );
            ui.add_space(8.0);
            radios(ui, &mut check, &own);
            ui.add_space(8.0);
            ui.label(RichText::new("You can change this on the Files tab, under Programs.").color(theme::muted(ui)));
            ui.add_space(6.0);
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.add(theme::tone_button(ui, "OK", theme::Tone::Accent)).clicked()
            })
            .inner
        });
        if modal.inner {
            self.choose(check);
        } else if modal.should_close() {
            self.asking = None;
        } else {
            self.asking = Some(check);
        }
    }

    /// The notice of a newer release, opened from the toolbar: the first
    /// paragraph of its notes, its page, and the choice
    pub fn notice(&mut self, ctx: &egui::Context) {
        if !self.notice_open {
            return;
        }
        let Some((version, release)) = self.newer().map(|(v, r)| (v, r.clone())) else {
            self.notice_open = false;
            return;
        };
        let own = self.own.clone();
        let mut open = true;
        let mut check = true;
        egui::Window::new("New XNova version")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            // at the top right, below the tabs
            .anchor(egui::Align2::RIGHT_TOP, egui::vec2(-12.0, 80.0))
            .show(ctx, |ui| {
                ui.set_width(440.0);
                ui.label(theme::bold(format!("XNova {version} is available")).size(15.0).color(theme::accent_text(ui)));
                ui.label(RichText::new(format!("You have {own}.")).color(theme::muted(ui)));
                if !release.summary.is_empty() {
                    ui.add_space(6.0);
                    ui.label(&release.summary);
                }
                ui.add_space(8.0);
                let page = release.page();
                if ui
                    .add(theme::tone_button(ui, "Open the release page", theme::Tone::Accent))
                    .on_hover_text(&page)
                    .clicked()
                {
                    ui.ctx().open_url(egui::OpenUrl::new_tab(&page));
                }
                ui.add_space(10.0);
                radios(ui, &mut check, &own);
            });
        if !check {
            self.choose(false);
        }
        self.notice_open = open && check;
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use egui_kittest::kittest::Queryable;
    use egui_kittest::Harness;
    use std::sync::{Arc, Mutex};
    use std::time::Instant;

    /// What a stand-in for GitHub was sent: method, path and headers (names in
    /// lower case, sorted)
    type Seen = Arc<Mutex<Vec<(String, String, Vec<(String, String)>)>>>;

    /// A stand-in for GitHub on 127.0.0.1, answering every request with
    /// `status` and `body` after `delay`; its address and what it was sent
    fn stand_in(status: u16, body: &'static str, delay: Duration) -> (String, Seen) {
        let server = tiny_http::Server::http("127.0.0.1:0").expect("a local server");
        let port = server.server_addr().to_ip().expect("a port").port();
        let seen: Seen = Arc::default();
        let log = seen.clone();
        std::thread::spawn(move || {
            for request in server.incoming_requests() {
                let mut headers: Vec<(String, String)> = request
                    .headers()
                    .iter()
                    .map(|h| (h.field.as_str().as_str().to_ascii_lowercase(), h.value.as_str().to_string()))
                    .collect();
                headers.sort();
                log.lock().unwrap().push((request.method().to_string(), request.url().to_string(), headers));
                std::thread::sleep(delay);
                let _ = request.respond(tiny_http::Response::from_string(body).with_status_code(status));
            }
        });
        (format!("http://127.0.0.1:{port}/repos/xLinkKnight/XNova/releases/latest"), seen)
    }

    /// GitHub's answer, shortened, with a page elsewhere that must not be used
    const ANSWER: &str = r#"{"tag_name": "v9.9.9", "name": "XNova v9.9.9", "draft": false, "prerelease": false,
        "html_url": "https://example.com/not-xnova",
        "body": "XNova 9.9.9 adds **everything** (`.d` too).\r\nSecond line.\r\n\r\n### What changes for you\r\n- more"}"#;

    /// An empty folder for one test's update-check.json
    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("xnova-update-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir.join("update-check.json")
    }

    /// Poll until the answer has come
    fn wait(updates: &mut Updates) {
        let t = Instant::now();
        while updates.answer.is_some() {
            assert!(t.elapsed() < Duration::from_secs(30), "no answer");
            std::thread::sleep(Duration::from_millis(10));
            updates.poll();
        }
    }

    #[test]
    fn versions_compare_as_numbers() {
        let v = |s: &str| Version::parse(s).unwrap_or_else(|| panic!("{s:?}"));
        assert!(v("v2.1.10") > v("v2.1.9"), "2.1.10 comes after 2.1.9 (as text it would not)");
        assert!(v("v2.5.0") > v("2.1.10"));
        assert!(v("v10.0.0") > v("v9.9.9"));
        assert_eq!(v("v2.5.0"), v("2.5.0"));
        assert_eq!(v("v2.6"), v("2.6.0"));
        assert_eq!(v("V3"), v("3.0.0"));
        assert_eq!(v(OWN), v(&format!("v{OWN}")));
        assert_eq!(v("v2.1.10").to_string(), "2.1.10");
        for odd in [
            "", "v", "v2.6.0-beta", "2..1", "1.2.3.4", "x2.0", " 2.0.0", "2.0.0 ", "v-1.0", "v1.0.", "v1234567890.0.0",
            "v\u{ff12}.0.0", "javascript:alert(1)",
        ] {
            assert_eq!(Version::parse(odd), None, "{odd:?}");
        }
    }

    #[test]
    fn the_choice_holds_for_its_version() {
        let mut s = Saved::default();
        assert_eq!(s.standing("2.5.0"), Standing::Ask { check: true }, "first start: asked, Check preselected");
        s.choose("2.5.0", false);
        assert_eq!(s.standing("2.5.0"), Standing::Off, "not asked again in 2.5.0");
        assert_eq!(s.standing("2.6.0"), Standing::Ask { check: false }, "the next version asks again, Don't check preselected");
        s.choose("2.6.0", true);
        assert_eq!(s.standing("2.6.0"), Standing::Check);
        assert_eq!(s.standing("2.5.0"), Standing::Off, "2.5.0 keeps its no");
        assert_eq!(s.standing("2.7.0"), Standing::Check, "a yes carries over without asking");
        s.choose("2.5.0", true);
        assert_eq!(s.standing("2.5.0"), Standing::Check, "changed on the Files tab");
        assert!(s.off_in.is_empty());
        s.choose("2.7.0", false);
        s.choose("2.7.0", false);
        assert_eq!(s.off_in, ["2.7.0"], "kept once");
    }

    #[test]
    fn at_most_once_a_day() {
        let mut s = Saved::default();
        assert!(s.due(1_000_000), "never asked");
        s.last_attempt = Some(1_000_000);
        assert!(!s.due(1_000_000));
        assert!(!s.due(1_000_000 + DAY - 1), "23:59:59 later");
        assert!(s.due(1_000_000 + DAY), "a day later");
        assert!(s.due(999_000), "the clock went back");
    }

    #[test]
    fn the_notes_first_paragraph_as_plain_text() {
        let body = "XNova 2.5.0 adds a **raw-data viewer** (`.d` and `.raw`).\r\nSecond line.\r\n\r\n### What changes\r\n- more";
        assert_eq!(summary(body), "XNova 2.5.0 adds a raw-data viewer (.d and .raw). Second line.");
        assert_eq!(summary("### A heading first\n\nThe text.\n"), "The text.");
        assert_eq!(summary(""), "");
        assert_eq!(summary("a\u{7}b\tc"), "ab c", "control characters dropped, white space kept");
        let long = summary(&"word, ".repeat(300));
        assert!(long.chars().count() <= SUMMARY_CHARS + 1, "{}", long.len());
        assert!(long.ends_with("word…"), "cut after a word: {long:?}");
    }

    #[test]
    fn an_answer_names_a_release_or_nothing() {
        let release = parse_release(ANSWER).unwrap();
        assert_eq!(release, Release { tag: "v9.9.9".into(), summary: "XNova 9.9.9 adds everything (.d too). Second line.".into() });
        assert_eq!(
            release.page(),
            "https://github.com/xLinkKnight/XNova/releases/tag/v9.9.9",
            "the page is built from the version, never taken from the answer"
        );
        assert_eq!(parse_release(r#"{"tag_name": "v2.6.0", "body": null}"#).unwrap().summary, "");
        for refused in [
            r#"{"tag_name": "v2.6.0", "prerelease": true}"#,
            r#"{"tag_name": "v2.6.0", "draft": true}"#,
            r#"{"tag_name": "javascript:alert(1)"}"#,
            r#"{"message": "Not Found"}"#,
            "<html>",
        ] {
            assert!(parse_release(refused).is_err(), "{refused}");
        }
        // a tag kept in the file that is not a version is never shown (nor linked)
        let s = Saved { latest: Some(Release { tag: "https://example.com".into(), summary: String::new() }), ..Default::default() };
        assert!(s.newer_than("2.5.0").is_none());
    }

    /// The whole check against a stand-in for GitHub: nothing is asked before
    /// the dialog's yes; then exactly one request, with these headers only; not
    /// again the same day; again the next day; never after a no for this
    /// version; and the next version asks for the choice again
    #[test]
    fn github_is_asked_once_a_day_after_a_yes() {
        let (url, seen) = stand_in(200, ANSWER, Duration::ZERO);
        let path = scratch("flow");
        let ctx = egui::Context::default();

        let mut first = Updates::at(Some(path.clone()), &url, "2.5.0");
        assert_eq!(first.asking, Some(true), "first start: the dialog, Check preselected");
        first.start(&ctx);
        assert!(first.answer.is_none() && seen.lock().unwrap().is_empty(), "nothing asked before OK");
        assert!(!path.exists(), "nothing kept before OK");
        first.choose(true);
        first.start(&ctx);
        wait(&mut first);
        {
            let requests = seen.lock().unwrap();
            assert_eq!(requests.len(), 1);
            let (method, at, headers) = &requests[0];
            assert_eq!((method.as_str(), at.as_str()), ("GET", "/repos/xLinkKnight/XNova/releases/latest"));
            let names: Vec<&str> = headers.iter().map(|(n, _)| n.as_str()).collect();
            assert_eq!(names, ["accept", "accept-encoding", "host", "user-agent"], "{headers:?}");
            let value = |n: &str| headers.iter().find(|(k, _)| k == n).map(|(_, v)| v.as_str());
            assert_eq!(value("user-agent"), Some(concat!("XNova/", env!("CARGO_PKG_VERSION"), " (sage-gui)")));
            assert_eq!(value("accept"), Some("application/vnd.github+json"));
            assert_eq!(value("accept-encoding"), Some("gzip"));
        }
        assert_eq!(first.saved.latest.as_ref().map(|r| r.tag.as_str()), Some("v9.9.9"));
        assert!(first.saved.last_attempt.is_some() && first.saved.last_error.is_none());
        assert_eq!(first.newer().map(|(v, _)| v.to_string()), Some("9.9.9".into()));
        assert_eq!(load(&path), first.saved, "kept in the file");

        // a second start the same day: asks nothing, still tells
        let mut again = Updates::at(Some(path.clone()), &url, "2.5.0");
        assert_eq!(again.asking, None, "a yes is not asked again");
        again.start(&ctx);
        assert!(again.answer.is_none());
        assert_eq!(seen.lock().unwrap().len(), 1);
        assert!(again.newer().is_some(), "the release found earlier is still shown");

        // the next day: asked again
        change(&path, |s| s.last_attempt = Some(now() - DAY));
        let mut next_day = Updates::at(Some(path.clone()), &url, "2.5.0");
        next_day.start(&ctx);
        wait(&mut next_day);
        assert_eq!(seen.lock().unwrap().len(), 2);

        // "Don't check" in 2.5.0: nothing asked or shown, even a day later
        next_day.choose(false);
        assert!(next_day.newer().is_none());
        change(&path, |s| s.last_attempt = Some(now() - DAY));
        let mut off = Updates::at(Some(path.clone()), &url, "2.5.0");
        assert_eq!(off.asking, None, "not asked again in 2.5.0");
        off.start(&ctx);
        assert!(off.answer.is_none());
        assert!(off.newer().is_none());
        assert_eq!(seen.lock().unwrap().len(), 2);

        // the next version asks again, with Don't check preselected; with
        // a yes, it checks, and the release it is itself is not newer
        let mut installed = Updates::at(Some(path.clone()), &url, "9.9.9");
        assert_eq!(installed.asking, Some(false));
        installed.choose(true);
        installed.start(&ctx);
        wait(&mut installed);
        assert_eq!(seen.lock().unwrap().len(), 3);
        assert!(installed.newer().is_none());
        // ...while 2.5.0 keeps its no
        assert_eq!(Updates::at(Some(path.clone()), &url, "2.5.0").saved.standing("2.5.0"), Standing::Off);
    }

    #[test]
    fn failures_are_quiet_count_for_the_day_and_never_hold_up_the_start() {
        let ctx = egui::Context::default();
        let yes = Saved {
            check: Some(true),
            latest: Some(Release { tag: "v2.6.0".into(), summary: "Found before.".into() }),
            ..Default::default()
        };

        // GitHub answers with an error: kept as the reason, the release found
        // before stays, and the day is used up
        let (url, seen) = stand_in(500, "oops", Duration::ZERO);
        let path = scratch("failure");
        save(&path, &yes).unwrap();
        let mut failed = Updates::at(Some(path.clone()), &url, "2.5.0");
        failed.start(&ctx);
        wait(&mut failed);
        assert_eq!(seen.lock().unwrap().len(), 1);
        assert_eq!(failed.saved.last_error.as_deref(), Some("GitHub answered 500"));
        assert_eq!(failed.saved.latest, yes.latest, "the release found before stays");
        assert!(failed.newer().is_some());
        let mut again = Updates::at(Some(path.clone()), &url, "2.5.0");
        again.start(&ctx);
        assert!(again.answer.is_none(), "a failed attempt counts for the day");

        // nobody listening, and answers that are not a release: errors
        let closed = {
            let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
            format!("http://127.0.0.1:{}/", listener.local_addr().unwrap().port())
        };
        assert!(fetch(&closed).unwrap_err().starts_with("GitHub could not be reached"));
        let (junk, _) = stand_in(200, "<html>", Duration::ZERO);
        assert_eq!(fetch(&junk).unwrap_err(), "GitHub's answer is not JSON");

        // a slow answer: the start does not wait for it
        let (slow, _) = stand_in(200, ANSWER, Duration::from_secs(2));
        let path = scratch("slow");
        save(&path, &yes).unwrap();
        let mut patient = Updates::at(Some(path), &slow, "2.5.0");
        let t = Instant::now();
        patient.start(&ctx);
        assert!(t.elapsed() < Duration::from_millis(500), "{:?}", t.elapsed());
        assert!(patient.answer.is_some());
        wait(&mut patient);
        assert_eq!(patient.saved.latest.as_ref().map(|r| r.tag.as_str()), Some("v9.9.9"));
    }

    /// Without a file to keep the choice in (tests), nothing is asked or shown
    #[test]
    fn nothing_without_a_place_to_keep_the_choice() {
        let mut updates = Updates::load();
        assert_eq!(updates.asking, None);
        updates.start(&egui::Context::default());
        assert!(updates.answer.is_none());
        assert!(updates.newer().is_none());
    }

    /// The dialog in the window: nothing is kept until OK, then the choice made
    #[test]
    fn the_dialog_keeps_the_choice_made_with_ok() {
        let path = scratch("dialog");
        let mut updates = Updates::at(Some(path.clone()), "http://127.0.0.1:9/", "2.5.0");
        {
            let mut installed = false;
            let mut harness = Harness::builder().with_size(egui::vec2(800.0, 500.0)).build(|ctx| {
                // fonts take effect on the frame after they are set: draw from the second
                if !installed {
                    theme::install(ctx, false);
                    installed = true;
                    return;
                }
                updates.dialog(ctx);
            });
            harness.run();
            assert!(harness.query_by_label("Check for new versions").is_some());
            harness.get_by_label("Don't check for new versions while I use XNova 2.5.0").click();
            harness.run();
            assert!(!path.exists(), "nothing kept before OK");
            harness.get_by_label("OK").click();
            harness.run();
            assert!(harness.query_by_label("OK").is_none(), "the dialog closed");
        }
        assert_eq!(updates.asking, None);
        assert_eq!(load(&path).standing("2.5.0"), Standing::Off);
    }

    /// The real request: `cargo test -p sage-gui real_github -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn real_github() {
        let release = fetch(LATEST_URL).expect("GitHub's answer");
        println!("{release:?}\n{}", release.page());
        let version = Version::parse(&release.tag).expect("a version");
        assert!(version >= Version::parse("2.5.0").unwrap());
        assert!(!release.summary.is_empty());
    }
}
