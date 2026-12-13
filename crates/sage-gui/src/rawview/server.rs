//! The raw-data viewer's local server: 127.0.0.1 only, on a free port, for as
//! long as sage-gui runs. It serves the viewer's page (built into sage-gui)
//! and its API under `/api/`: runs (`.d` folders), their heat maps, spectra
//! and traces, results folders, their tables and the panels of one match.
//!
//! Binding to 127.0.0.1 keeps other computers out, but not other web pages
//! open in the same browser: they could send requests to this port too. So
//! every API request must carry this session's random token (the page gets
//! it in its address), and requests whose `Host` or `Origin` is not this
//! server are refused (DNS rebinding). The page also forbids being framed.
//!
//! It also serves results explorers too large to hold their data in one page
//! (`open_explorer`): the page reads Parquet tables from the `explorer`
//! folder beside it, which a browser does not allow a `file://` page to do.
//! Their addresses carry the token in the path, since the page's own
//! requests are relative to it, and only `explorer.html` and the files under
//! `explorer/` are served.

use super::picker;
use super::results::{Folder, PanelSettings};
use super::run::{Axes, Level, MapRequest, Run, SpectrumRef, TraceRequest};
use super::table::Query;
use crate::viewer::model::Model;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, RwLock};

/// The page, built into sage-gui (`XNOVA_RAWVIEW_PAGE` = a folder: read from
/// there instead, while working on it)
const PAGE: [(&str, &str); 9] = [
    ("index.html", include_str!("page/index.html")),
    ("app.css", include_str!("page/app.css")),
    ("util.js", include_str!("page/util.js")),
    ("plots.js", include_str!("page/plots.js")),
    ("heatmap.js", include_str!("page/heatmap.js")),
    ("table.js", include_str!("page/table.js")),
    ("match.js", include_str!("page/match.js")),
    ("figures.js", include_str!("page/figures.js")),
    ("app.js", include_str!("page/app.js")),
];

/// Runs and results folders remembered between sessions
const RECENT_KEPT: usize = 12;

struct State {
    port: u16,
    token: String,
    runs: RwLock<Vec<Arc<Run>>>,
    folders: RwLock<Vec<Arc<Folder>>>,
    /// results folders whose explorer this server serves (canonical paths)
    explorers: RwLock<Vec<PathBuf>>,
    /// runs open one at a time (a second or two each), and so do folders
    opening: Mutex<()>,
    opening_folder: Mutex<()>,
}

pub struct Server {
    state: Arc<State>,
    http: Arc<tiny_http::Server>,
    thread: Option<std::thread::JoinHandle<()>>,
}

/// A random token (128 bits, hex)
fn new_token() -> Result<String, String> {
    let mut bytes = [0u8; 16];
    getrandom::getrandom(&mut bytes).map_err(|e| format!("no random numbers for the session token: {e}"))?;
    Ok(bytes.iter().map(|b| format!("{b:02x}")).collect())
}

impl Server {
    pub fn start() -> Result<Server, String> {
        let http = Arc::new(tiny_http::Server::http("127.0.0.1:0").map_err(|e| format!("raw-data viewer server: {e}"))?);
        let port = http.server_addr().to_ip().map(|a| a.port()).ok_or("raw-data viewer server: no port")?;
        let state = Arc::new(State {
            port,
            token: new_token()?,
            runs: RwLock::new(Vec::new()),
            folders: RwLock::new(Vec::new()),
            explorers: RwLock::new(Vec::new()),
            opening: Mutex::new(()),
            opening_folder: Mutex::new(()),
        });
        let (h, s) = (http.clone(), state.clone());
        let thread = std::thread::Builder::new()
            .name("rawview-server".into())
            .spawn(move || {
                for request in h.incoming_requests() {
                    let s = s.clone();
                    let _ = std::thread::Builder::new().name("rawview-request".into()).spawn(move || handle(&s, request));
                }
            })
            .map_err(|e| e.to_string())?;
        Ok(Server { state, http, thread: Some(thread) })
    }

    /// The page's address (with this session's token), and what it opens
    pub fn url(&self, extra: &[(&str, String)]) -> String {
        let mut url = format!("http://127.0.0.1:{}/?t={}", self.state.port, self.state.token);
        for (k, v) in extra {
            url.push_str(&format!("&{k}={}", crate::xiview::server::encode(v)));
        }
        url
    }

    /// Read a results folder (slow: its matches and FASTA) and keep it open;
    /// returns its id
    pub fn open_results(&self, folder: &Path) -> Result<u32, String> {
        open_folder(&self.state, folder).map(|f| f.id)
    }

    /// The address of a results folder's explorer: its `explorer.html`, which
    /// reads the Parquet tables in `explorer/` from this server
    pub fn open_explorer(&self, folder: &Path) -> Result<String, String> {
        let folder = std::fs::canonicalize(folder).map_err(|e| format!("{}: {e}", folder.display()))?;
        if !folder.join("explorer.html").is_file() {
            return Err(format!("{} holds no explorer.html", folder.display()));
        }
        let mut list = self.state.explorers.write().map_err(|_| "the server's list of explorers is unusable".to_string())?;
        let id = match list.iter().position(|f| *f == folder) {
            Some(i) => i,
            None => {
                list.push(folder);
                list.len() - 1
            }
        };
        Ok(format!("http://127.0.0.1:{}/explorer/{}/{id}/explorer.html", self.state.port, self.state.token))
    }

    /// The table row of a spectrum's match in an open results folder
    pub fn find_row(&self, folder: u32, file: &str, scan: &str, crosslinks: bool) -> Option<(String, usize)> {
        let f = self.state.folders.read().ok()?.iter().find(|f| f.id == folder).cloned()?;
        f.find_row(file, scan, crosslinks)
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        self.http.unblock();
        if let Some(t) = self.thread.take() {
            let _ = t.join();
        }
    }
}

// ---------------------------------------------------------------- recent files

fn recent_path() -> Option<PathBuf> {
    // tests neither read nor add to the user's list (the user guide's
    // pictures show none)
    if cfg!(test) {
        return None;
    }
    let base = std::env::var_os("APPDATA").or_else(|| std::env::var_os("HOME"))?;
    Some(PathBuf::from(base).join("sage-gui").join("rawview.json"))
}

fn recent() -> Value {
    recent_path().and_then(|p| std::fs::read_to_string(p).ok()).and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_else(
        || json!({"runs": [], "results": []}),
    )
}

fn remember(kind: &str, path: &Path) {
    let Some(file) = recent_path() else { return };
    let mut all = recent();
    let text = path.display().to_string();
    let mut list: Vec<String> =
        all[kind].as_array().into_iter().flatten().filter_map(|v| v.as_str().map(String::from)).filter(|p| *p != text).collect();
    list.insert(0, text);
    list.truncate(RECENT_KEPT);
    all[kind] = json!(list);
    if let Some(dir) = file.parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    let _ = std::fs::write(file, serde_json::to_vec_pretty(&all).unwrap_or_default());
}

// ---------------------------------------------------------------- runs and folders

fn open_run(state: &State, path: &Path) -> Result<Arc<Run>, String> {
    let path = super::run::run_path(path);
    let find = |state: &State| state.runs.read().ok().and_then(|r| r.iter().find(|r| r.path == path).cloned());
    if let Some(run) = find(state) {
        return Ok(run);
    }
    let _one = state.opening.lock().map_err(|e| e.to_string())?;
    if let Some(run) = find(state) {
        return Ok(run);
    }
    let run = Arc::new(Run::open(&path)?);
    state.runs.write().map_err(|e| e.to_string())?.push(run.clone());
    remember("runs", &path);
    Ok(run)
}

fn run_id(state: &State, run: &Arc<Run>) -> usize {
    state.runs.read().map(|r| r.iter().position(|x| Arc::ptr_eq(x, run)).map(|i| i + 1).unwrap_or(0)).unwrap_or(0)
}

fn open_folder(state: &State, path: &Path) -> Result<Arc<Folder>, String> {
    let find = |state: &State| state.folders.read().ok().and_then(|f| f.iter().find(|f| f.path == path).cloned());
    if let Some(f) = find(state) {
        return Ok(f);
    }
    // one at a time (reading a folder takes seconds; runs open meanwhile)
    let _one = state.opening_folder.lock().map_err(|e| e.to_string())?;
    if let Some(f) = find(state) {
        return Ok(f);
    }
    let id = state.folders.read().map(|f| f.len() as u32 + 1).unwrap_or(1);
    let folder = Arc::new(Folder::load(path, id)?);
    state.folders.write().map_err(|e| e.to_string())?.push(folder.clone());
    remember("results", path);
    Ok(folder)
}

// ---------------------------------------------------------------- HTTP

fn header(name: &str, value: &str) -> tiny_http::Header {
    tiny_http::Header::from_bytes(name.as_bytes(), value.as_bytes()).expect("valid header")
}

fn respond(request: tiny_http::Request, status: u16, kind: &str, body: Vec<u8>, extra: &[(&str, String)]) {
    let mut response = tiny_http::Response::from_data(body)
        .with_status_code(status)
        .with_header(header("Content-Type", kind))
        .with_header(header("Cache-Control", "no-store"))
        .with_header(header("X-Content-Type-Options", "nosniff"))
        .with_header(header("Referrer-Policy", "no-referrer"))
        .with_header(header("X-Frame-Options", "DENY"))
        .with_header(header(
            "Content-Security-Policy",
            "default-src 'self'; img-src 'self' data: blob:; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'; \
             base-uri 'none'; form-action 'none'",
        ));
    for (k, v) in extra {
        response = response.with_header(header(k, v));
    }
    let _ = request.respond(response);
}

/// A results explorer's page holds its scripts and styles (no other site's);
/// it reads only from this server
const EXPLORER_CSP: &str = "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data: blob:; \
                            connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'";

/// A file of a results explorer, streamed from disk
fn respond_file(request: tiny_http::Request, kind: &str, file: std::fs::File) {
    let response = tiny_http::Response::from_file(file)
        .with_header(header("Content-Type", kind))
        .with_header(header("Cache-Control", "no-store"))
        .with_header(header("X-Content-Type-Options", "nosniff"))
        .with_header(header("Referrer-Policy", "no-referrer"))
        .with_header(header("X-Frame-Options", "DENY"))
        .with_header(header("Content-Security-Policy", EXPLORER_CSP));
    let _ = request.respond(response);
}

fn respond_json(request: tiny_http::Request, value: &Value) {
    respond(request, 200, "application/json", serde_json::to_vec(value).unwrap_or_default(), &[]);
}

fn fail(request: tiny_http::Request, status: u16, message: &str) {
    respond(request, status, "application/json", serde_json::to_vec(&json!({"error": message})).unwrap_or_default(), &[]);
}

fn header_value(request: &tiny_http::Request, name: &str) -> Option<String> {
    request.headers().iter().find(|h| h.field.as_str().as_str().eq_ignore_ascii_case(name)).map(|h| h.value.as_str().to_string())
}

/// Is the request for this server (`Host`), from its own page (`Origin`)?
fn same_site(state: &State, request: &tiny_http::Request) -> bool {
    let ours = |host: &str| host == format!("127.0.0.1:{}", state.port) || host == format!("localhost:{}", state.port);
    let host_ok = header_value(request, "Host").is_some_and(|h| ours(h.trim()));
    let origin_ok = match header_value(request, "Origin") {
        None => true,
        Some(o) => o.strip_prefix("http://").is_some_and(|h| ours(h.trim_end_matches('/'))),
    };
    host_ok && origin_ok
}

fn decode(text: &str) -> String {
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        let hex = |j: usize| bytes.get(j).and_then(|&c| (c as char).to_digit(16));
        match bytes[i] {
            b'+' => out.push(b' '),
            b'%' => match (hex(i + 1), hex(i + 2)) {
                (Some(h), Some(l)) => {
                    out.push((h * 16 + l) as u8);
                    i += 2;
                }
                _ => out.push(b'%'),
            },
            b => out.push(b),
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn split_url(url: &str) -> (String, HashMap<String, String>) {
    let (path, query) = url.split_once('?').unwrap_or((url, ""));
    let params = query
        .split('&')
        .filter(|p| !p.is_empty())
        .map(|p| {
            let (k, v) = p.split_once('=').unwrap_or((p, ""));
            (decode(k), decode(v))
        })
        .collect();
    (decode(path), params)
}

fn content_type(name: &str) -> &'static str {
    match name.rsplit('.').next().unwrap_or("") {
        "html" => "text/html; charset=utf-8",
        "js" => "text/javascript; charset=utf-8",
        "css" => "text/css; charset=utf-8",
        "svg" => "image/svg+xml",
        "png" => "image/png",
        "json" => "application/json; charset=utf-8",
        "parquet" => "application/vnd.apache.parquet",
        _ => "application/octet-stream",
    }
}

fn page_file(name: &str) -> Option<Vec<u8>> {
    if let Some(dir) = std::env::var_os("XNOVA_RAWVIEW_PAGE") {
        if PAGE.iter().any(|(n, _)| *n == name) {
            if let Ok(bytes) = std::fs::read(Path::new(&dir).join(name)) {
                return Some(bytes);
            }
        }
    }
    if name == "logo.png" {
        return Some(include_bytes!("../../assets/xnova.png").to_vec());
    }
    PAGE.iter().find(|(n, _)| *n == name).map(|(_, text)| text.as_bytes().to_vec())
}

fn handle(state: &State, mut request: tiny_http::Request) {
    if !same_site(state, &request) {
        return fail(request, 403, "this server only answers its own page");
    }
    let (path, params) = split_url(request.url());
    let path = path.trim_start_matches('/').to_string();
    if let Some(rest) = path.strip_prefix("explorer/") {
        return explorer_file(state, request, rest);
    }
    let Some(api) = path.strip_prefix("api/").map(String::from) else {
        let name = if path.is_empty() { "index.html" } else { path.as_str() };
        return match page_file(name) {
            Some(bytes) => respond(request, 200, content_type(name), bytes, &[]),
            None => fail(request, 404, "not found"),
        };
    };
    let token = header_value(&request, "X-XNova-Token").or_else(|| params.get("t").cloned());
    if token.as_deref() != Some(state.token.as_str()) {
        return fail(request, 403, "missing or wrong session token: open the viewer from XNova again");
    }
    let mut body = String::new();
    if *request.method() == tiny_http::Method::Post {
        let _ = request.as_reader().take(4 << 20).read_to_string(&mut body);
    }
    let parts: Vec<&str> = api.split('/').filter(|p| !p.is_empty()).collect();
    let result = route(state, &parts, &params, &body);
    match result {
        Ok(Reply::Json(v)) => respond_json(request, &v),
        Ok(Reply::Bytes(kind, bytes, extra)) => respond(request, 200, kind, bytes, &extra),
        Err((status, message)) => fail(request, status, &message),
    }
}

/// `/explorer/<token>/<id>/<file>`: a file of an explorer opened with
/// `open_explorer`
fn explorer_file(state: &State, request: tiny_http::Request, rest: &str) {
    let mut parts = rest.splitn(3, '/');
    let (token, id, file) = (parts.next().unwrap_or(""), parts.next().unwrap_or(""), parts.next().unwrap_or(""));
    if token != state.token {
        return fail(request, 403, "missing or wrong session token: open the results explorer from XNova again");
    }
    let folder = id.parse::<usize>().ok().and_then(|i| state.explorers.read().ok()?.get(i).cloned());
    match folder.and_then(|folder| explorer_path(&folder, file)).and_then(|path| std::fs::File::open(path).ok()) {
        Some(f) => respond_file(request, content_type(file), f),
        None => fail(request, 404, "not found"),
    }
}

/// `explorer.html` or a file under `explorer/` in a (canonical) results
/// folder: nothing else in it, and nothing outside it
fn explorer_path(folder: &Path, file: &str) -> Option<PathBuf> {
    let parts: Vec<&str> = file.split('/').collect();
    let allowed = file == "explorer.html" || (parts.len() >= 2 && parts[0] == "explorer");
    let clean = parts.iter().all(|p| !p.is_empty() && *p != "." && *p != ".." && !p.contains(['\\', ':', '\0']));
    if !allowed || !clean {
        return None;
    }
    let path = std::fs::canonicalize(parts.iter().fold(folder.to_path_buf(), |p, c| p.join(c))).ok()?;
    (path.starts_with(folder) && path.is_file()).then_some(path)
}

enum Reply {
    Json(Value),
    Bytes(&'static str, Vec<u8>, Vec<(&'static str, String)>),
}

type Answer = Result<Reply, (u16, String)>;

fn bad(message: impl Into<String>) -> (u16, String) {
    (400, message.into())
}

/// `superseded` (a newer view was asked for) is 409: the page drops it
fn failed(message: String) -> (u16, String) {
    if message == "superseded" {
        (409, message)
    } else {
        (500, message)
    }
}

fn num(params: &HashMap<String, String>, key: &str) -> Option<f64> {
    params.get(key).and_then(|v| v.parse::<f64>().ok()).filter(|v| v.is_finite())
}

fn pair(params: &HashMap<String, String>, a: &str, b: &str) -> Option<(f64, f64)> {
    Some((num(params, a)?, num(params, b)?)).filter(|(x, y)| y > x)
}

fn get_run(state: &State, id: &str) -> Result<Arc<Run>, (u16, String)> {
    let i: usize = id.parse().map_err(|_| bad("no such run"))?;
    state.runs.read().ok().and_then(|r| r.get(i.wrapping_sub(1)).cloned()).ok_or((404, "no such run".into()))
}

fn get_folder(state: &State, id: &str) -> Result<Arc<Folder>, (u16, String)> {
    let i: u32 = id.parse().map_err(|_| bad("no such results folder"))?;
    state.folders.read().ok().and_then(|f| f.iter().find(|f| f.id == i).cloned()).ok_or((404, "no such results folder".into()))
}

fn body_json(body: &str) -> Value {
    serde_json::from_str(body).unwrap_or(Value::Null)
}

fn route(state: &State, parts: &[&str], params: &HashMap<String, String>, body: &str) -> Answer {
    match parts {
        ["state"] => Ok(Reply::Json(json!({
            "runs": state.runs.read().map(|r| r.iter().enumerate().map(|(i, r)| json!({"id": i + 1, "name": r.name, "path": r.path})).collect::<Vec<_>>()).unwrap_or_default(),
            "results": state.folders.read().map(|f| f.iter().map(|f| json!({"id": f.id, "name": f.name, "path": f.path})).collect::<Vec<_>>()).unwrap_or_default(),
            "recent": recent(),
        }))),
        ["runs", "pick"] | ["runs", "pick_raw"] | ["runs", "open"] => {
            let picked = match parts[1] {
                "pick" => Some(picker::pick_folder("Open a timsTOF run (.d folder)")),
                "pick_raw" => Some(picker::pick_file("Open a Thermo run (.raw file)", "Thermo RAW", &["raw", "RAW"])),
                _ => None,
            };
            let path = if let Some(picked) = picked {
                match picked.map_err(|e| (409, e))? {
                    Some(p) => p,
                    None => return Ok(Reply::Json(json!({"cancelled": true}))),
                }
            } else {
                PathBuf::from(body_json(body)["path"].as_str().unwrap_or("").trim().trim_matches('"'))
            };
            let run = open_run(state, &path).map_err(bad)?;
            Ok(Reply::Json(run_info(state, &run)))
        }
        ["runs", id, what] => {
            let run = get_run(state, id)?;
            match *what {
                "info" => Ok(Reply::Json(run_info(state, &run))),
                "map" => map(&run, params),
                "spectrum" => spectrum(&run, params),
                "selection" => selection(&run, params),
                "ids" => {
                    let folder = get_folder(state, params.get("results").map(String::as_str).unwrap_or(""))?;
                    // the run's name in the results (the folder name)
                    Ok(Reply::Json(folder.ids(&run.name)))
                }
                _ => Err((404, "not found".into())),
            }
        }
        ["results", "pick"] | ["results", "open"] => {
            let path = if parts[1] == "pick" {
                match picker::pick_folder("Open an XNova results folder").map_err(|e| (409, e))? {
                    Some(p) => p,
                    None => return Ok(Reply::Json(json!({"cancelled": true}))),
                }
            } else {
                PathBuf::from(body_json(body)["path"].as_str().unwrap_or("").trim().trim_matches('"'))
            };
            let folder = open_folder(state, &path).map_err(bad)?;
            Ok(Reply::Json(folder_info(&folder)))
        }
        ["results", id, "info"] => {
            let folder = get_folder(state, id)?;
            Ok(Reply::Json(folder_info(&folder)))
        }
        ["results", id, "locate"] => {
            let folder = get_folder(state, id)?;
            let dir = match body_json(body)["path"].as_str() {
                Some(p) if !p.trim().is_empty() => PathBuf::from(p.trim().trim_matches('"')),
                _ => match picker::pick_folder("Where are the runs of these results now?").map_err(|e| (409, e))? {
                    Some(p) => p,
                    None => return Ok(Reply::Json(json!({"cancelled": true}))),
                },
            };
            let found = folder.locate(&dir);
            let mut info = folder_info(&folder);
            info["found"] = json!(found);
            Ok(Reply::Json(info))
        }
        ["results", id, "open_run"] => {
            let folder = get_folder(state, id)?;
            let name = params.get("name").ok_or_else(|| bad("no run name"))?;
            let path = folder.run_path(name).ok_or((404, format!("{name}: not found; use Locate runs")))?;
            let run = open_run(state, &path).map_err(bad)?;
            Ok(Reply::Json(run_info(state, &run)))
        }
        ["results", id, "columns", table] => {
            let t = get_folder(state, id)?.table(table).map_err(bad)?;
            Ok(Reply::Json(json!({
                "table": t.file, "rows": t.rows, "linked": t.link.is_some(),
                "columns": t.columns.iter().map(|c| json!({
                    "name": c.name, "kind": if c.is_number() { "number" } else { "text" }, "choices": c.choices,
                })).collect::<Vec<_>>(),
            })))
        }
        ["results", id, "query", table] => {
            let t = get_folder(state, id)?.table(table).map_err(bad)?;
            let query: Query = serde_json::from_str(body).map_err(|e| bad(format!("query: {e}")))?;
            let rows = t.rows_of(&query).map_err(bad)?;
            let limit = query.limit.unwrap_or(200).min(2000);
            let page: Vec<Value> = rows
                .iter()
                .skip(query.offset)
                .take(limit)
                .map(|&r| {
                    let mut values = vec![json!(r)];
                    values.extend(t.row(r as usize).into_iter().map(Value::String));
                    Value::Array(values)
                })
                .collect();
            Ok(Reply::Json(json!({"total": t.rows, "filtered": rows.len(), "offset": query.offset, "rows": page})))
        }
        ["results", id, "histogram", table] => {
            let t = get_folder(state, id)?.table(table).map_err(bad)?;
            let query: Query = serde_json::from_str(body).map_err(|e| bad(format!("query: {e}")))?;
            let col = params.get("col").ok_or_else(|| bad("no column"))?;
            let bins = params.get("bins").and_then(|b| b.parse().ok()).unwrap_or(50);
            Ok(Reply::Json(t.histogram(&query, col, bins).map_err(bad)?))
        }
        ["results", id, "export", table] => {
            let folder = get_folder(state, id)?;
            let t = folder.table(table).map_err(bad)?;
            let query: Query = serde_json::from_str(params.get("q").map(String::as_str).unwrap_or("{}"))
                .map_err(|e| bad(format!("query: {e}")))?;
            let text = t.export(&query).map_err(bad)?;
            let stem = table.trim_end_matches(".tsv").trim_end_matches(".csv").trim_end_matches(".sage");
            let name = format!("{}_{stem}_filtered.tsv", folder.name).replace(['"', '\\', '/'], "_");
            Ok(Reply::Bytes(
                "text/tab-separated-values; charset=utf-8",
                text.into_bytes(),
                vec![("Content-Disposition", format!("attachment; filename=\"{name}\""))],
            ))
        }
        ["results", id, "find"] => {
            let folder = get_folder(state, id)?;
            let (file, scan) = (params.get("file").cloned().unwrap_or_default(), params.get("scan").cloned().unwrap_or_default());
            let crosslinks = params.get("kind").map(|k| k != "linear").unwrap_or(true);
            let found = folder.find_row(&file, &scan, crosslinks).or_else(|| folder.find_row(&file, &scan, !crosslinks));
            match found {
                Some((table, row)) => Ok(Reply::Json(json!({"table": table, "row": row}))),
                None => Err((404, format!("{file} scan {scan}: not in the results' tables"))),
            }
        }
        ["results", id, "panel"] => {
            let folder = get_folder(state, id)?;
            let table_name = params.get("table").ok_or_else(|| bad("no table"))?;
            let row: usize = params.get("row").and_then(|r| r.parse().ok()).ok_or_else(|| bad("no row"))?;
            let table = folder.table(table_name).map_err(bad)?;
            let (file, _) = table.spectrum_of(row).ok_or_else(|| bad("this table's rows do not point at spectra"))?;
            if folder.runs().iter().any(|r| r.name == file && !r.tims) {
                return Ok(Reply::Json(json!({"not_tims": file})));
            }
            let Some(path) = folder.run_path(&file) else {
                return Ok(Reply::Json(json!({"missing_run": file})));
            };
            let run = open_run(state, &path).map_err(bad)?;
            let mut settings = PanelSettings::default();
            if let Some(p) = num(params, "ppm").filter(|p| *p > 0.0 && *p < 500.0) {
                settings.ppm = p;
            }
            if let Some(w) = num(params, "rtw").filter(|w| *w > 0.0 && *w < 3600.0) {
                settings.rt_window = w;
            }
            settings.model = match params.get("model").map(String::as_str) {
                Some("ethcd") => Model::EThcd,
                Some("etd") => Model::Etd,
                Some("ead") => Model::Ead,
                Some("all") => Model::All,
                _ => Model::CidHcd,
            };
            let mut panel = folder.panel(&run, &table, row, settings).map_err(bad)?;
            panel["run"] = json!({"id": run_id(state, &run), "name": run.name});
            Ok(Reply::Json(panel))
        }
        _ => Err((404, "not found".into())),
    }
}

fn folder_info(folder: &Folder) -> Value {
    let runs = folder.runs();
    json!({
        "id": folder.id, "name": folder.name, "path": folder.path,
        "tables": folder.table_files,
        "runs": runs.iter().map(|r| json!({"name": r.name, "searched": r.searched, "path": r.path, "found": r.path.is_some(), "tims": r.tims})).collect::<Vec<_>>(),
        "matches": folder.model.matches.len(),
    })
}

fn run_info(state: &State, run: &Arc<Run>) -> Value {
    let ms1: Vec<&super::run::FrameMeta> = run.frames.iter().filter(|f| f.ms_level == 1).collect();
    let ms2: Vec<&super::run::FrameMeta> = run.frames.iter().filter(|f| f.ms_level == 2).collect();
    let keys = [
        ("InstrumentName", "Instrument"),
        ("InstrumentSerialNumber", "Serial number"),
        ("AcquisitionSoftware", "Software"),
        ("AcquisitionSoftwareVersion", "Software version"),
        ("AcquisitionDateTime", "Acquired"),
        ("OperatorName", "Operator"),
        ("SampleName", "Sample"),
        ("MethodName", "Method"),
        ("TimsCompressionType", "Compression type"),
    ];
    let acquisition = if !run.mobility {
        if ms2.is_empty() {
            "MS1 only"
        } else if run.dia.is_empty() {
            "DDA"
        } else {
            "DIA"
        }
    } else if run.frames.iter().any(|f| f.msms_type == 9) {
        "dia-PASEF"
    } else if run.frames.iter().any(|f| f.msms_type == 8) {
        "DDA-PASEF"
    } else if ms2.is_empty() {
        "MS1 only"
    } else {
        "MS/MS"
    };
    let dia: Vec<Value> = run
        .dia
        .iter()
        .map(|w| {
            let im = run.dia_im(w);
            json!({"group": w.group, "mz": [w.mz.0, w.mz.1], "im": im.map(|(a, b)| vec![a, b]),
                   "scans": [w.scan_begin, w.scan_end], "ce": w.collision_energy})
        })
        .collect();
    let round = |v: f64, d: f64| (v * d).round() / d;
    json!({
        "id": run_id(state, run),
        "name": run.name,
        "path": run.path,
        "vendor": run.vendor,
        "mobility": run.mobility,
        "acquisition": acquisition,
        "dia": dia,
        "frames": run.frames.len(),
        "ms1_frames": ms1.len(),
        "ms2_frames": ms2.len(),
        "precursors": run.precursors.len(),
        "spectra": run.spectra.len(),
        "ms1_events": ms1.iter().map(|f| f.peaks).sum::<u64>(),
        "ms2_events": ms2.iter().map(|f| f.peaks).sum::<u64>(),
        "rt_range": [run.frames.first().map(|f| f.rt).unwrap_or(0.0), run.frames.last().map(|f| f.rt).unwrap_or(0.0)],
        "mz_range": [run.mz_range.0, run.mz_range.1],
        "ms1_mz_range": run.survey_mz.map(|(a, b)| vec![a, b]),
        "im_range": [run.im_range.0, run.im_range.1],
        "scans": run.max_scans,
        "calibrated": run.calibrated,
        "metadata": keys.iter().filter_map(|(k, label)| run.metadata_value(k).filter(|v| !v.is_empty()).map(|v| json!([label, v]))).collect::<Vec<_>>(),
        "tic": {
            "ms1": {"rt": ms1.iter().map(|f| round(f.rt / 60.0, 1e4)).collect::<Vec<_>>(),
                    "sum": ms1.iter().map(|f| f.summed).collect::<Vec<_>>(),
                    "max": ms1.iter().map(|f| f.max).collect::<Vec<_>>(),
                    "id": ms1.iter().map(|f| f.id).collect::<Vec<_>>()},
            "ms2": {"rt": ms2.iter().map(|f| round(f.rt / 60.0, 1e4)).collect::<Vec<_>>(),
                    "sum": ms2.iter().map(|f| f.summed).collect::<Vec<_>>(),
                    "max": ms2.iter().map(|f| f.max).collect::<Vec<_>>(),
                    "id": ms2.iter().map(|f| f.id).collect::<Vec<_>>()},
        },
    })
}

fn map(run: &Run, params: &HashMap<String, String>) -> Answer {
    let axes = Axes::parse(params.get("axes").map(String::as_str).unwrap_or(""));
    let rt_all = (run.frames.first().map(|f| f.rt).unwrap_or(0.0), run.frames.last().map(|f| f.rt).unwrap_or(1.0));
    let (dx, dy) = match axes {
        Axes::RtMz => (rt_all, run.mz_range),
        Axes::RtIm => (rt_all, run.im_range),
        Axes::MzIm => (run.mz_range, run.im_range),
    };
    let req = MapRequest {
        axes,
        level: Level::parse(params.get("level").map(String::as_str).unwrap_or("1")),
        x: pair(params, "x0", "x1").unwrap_or(dx),
        y: pair(params, "y0", "y1").unwrap_or(dy),
        rt: pair(params, "rt0", "rt1"),
        im_cut: pair(params, "im0", "im1"),
        mz_cut: pair(params, "mz0", "mz1"),
        window_group: params.get("group").and_then(|v| v.parse().ok()),
        nx: params.get("nx").and_then(|v| v.parse().ok()).unwrap_or(1200),
        ny: params.get("ny").and_then(|v| v.parse().ok()).unwrap_or(460),
        floor: num(params, "floor").unwrap_or(0.0) as f32,
        precursor: params.get("precursor").and_then(|v| v.parse().ok()),
    };
    let (grid, kept) = run.map(&req).map_err(failed)?;
    let mut headers = vec![
        ("X-Events", grid.events.to_string()),
        ("X-Frames", grid.frames.to_string()),
        ("X-Millis", grid.millis.to_string()),
        ("X-Range", format!("{},{},{},{}", req.x.0, req.x.1, req.y.0, req.y.1)),
    ];
    if kept {
        headers.push(("X-Kept", "1".to_string()));
    }
    Ok(Reply::Bytes("application/octet-stream", grid.to_bytes(), headers))
}

fn round5(v: f64) -> f64 {
    (v * 1e5).round() / 1e5
}

fn spectrum(run: &Run, params: &HashMap<String, String>) -> Answer {
    // by index (what the viewer steps through), frame, or precursor
    let index = if let Some(i) = params.get("index").and_then(|v| v.parse::<usize>().ok()) {
        Some(i.min(run.spectra.len().saturating_sub(1)))
    } else if let Some(f) = params.get("frame").and_then(|v| v.parse::<usize>().ok()) {
        run.spectra.iter().position(|(_, s)| *s == SpectrumRef::Ms1 { frame: f })
    } else if let Some(p) = params.get("precursor").and_then(|v| v.parse::<usize>().ok()) {
        run.spectra.iter().position(|(_, s)| *s == SpectrumRef::Ms2 { precursor: p })
    } else if let Some(p) = params.get("native").and_then(|v| v.parse::<usize>().ok().or_else(|| sage_cloudpath::thermoraw::scan_number(v).map(|n| n as usize))) {
        run.spectra.iter().position(|(_, s)| *s == SpectrumRef::Ms2 { precursor: p })
    } else if let Some(rt) = num(params, "rt") {
        run.nearest_spectrum(rt, Level::parse(params.get("level").map(String::as_str).unwrap_or("1")))
    } else {
        Some(0)
    };
    let Some(index) = index.filter(|&i| i < run.spectra.len()) else { return Err((404, "no such spectrum".into())) };
    let (rt, what) = run.spectra[index];
    // MS2: a precursor's spectrum, or a DIA window's
    let ms2 = |s: &SpectrumRef| matches!(s, SpectrumRef::Ms2 { .. } | SpectrumRef::Dia { .. });
    let next_ms2 = run.spectra[index + 1..].iter().position(|(_, s)| ms2(s)).map(|i| index + 1 + i);
    let prev_ms2 = run.spectra[..index].iter().rposition(|(_, s)| ms2(s));
    let mut out = json!({"index": index, "total": run.spectra.len(), "rt": rt / 60.0, "next_ms2": next_ms2, "prev_ms2": prev_ms2});
    match what {
        SpectrumRef::Ms1 { frame } => {
            let scans = pair(params, "im0", "im1").and_then(|r| run.scans_of(frame, r));
            let (mz, intensity) = run.frame_spectrum(frame, scans, None).map_err(failed)?;
            let meta = run.frame(frame);
            out["kind"] = json!("ms1");
            out["frame"] = json!(frame);
            out["summed"] = json!(meta.map(|f| f.summed));
            out["peaks"] = json!(mz.len());
            out["mz"] = json!(mz.into_iter().map(round5).collect::<Vec<_>>());
            out["intensity"] = json!(intensity);
        }
        SpectrumRef::Dia { frame, window } => {
            let w = run.dia.get(window).cloned().ok_or_else(|| bad("no such DIA window"))?;
            let (mz, intensity) = run.frame_spectrum(frame, Some((w.scan_begin, w.scan_end)), None).map_err(failed)?;
            out["kind"] = json!("dia");
            out["frame"] = json!(frame);
            out["window"] = json!({"index": window, "group": w.group, "mz": [w.mz.0, w.mz.1], "im": run.dia_im(&w).map(|(a, b)| vec![a, b]),
                                   "scans": [w.scan_begin, w.scan_end], "ce": w.collision_energy});
            out["peaks"] = json!(mz.len());
            out["mz"] = json!(mz.into_iter().map(round5).collect::<Vec<_>>());
            out["intensity"] = json!(intensity);
        }
        SpectrumRef::Ms2 { precursor } => {
            let s = run.ms2_spectrum(precursor).map_err(failed)?;
            out["native_id"] = json!(run.native_id(precursor));
            let p = run.precursor(precursor);
            let windows = run.windows.get(&precursor).cloned().unwrap_or_default();
            out["kind"] = json!("ms2");
            out["precursor"] = json!(p.map(|p| json!({
                "id": p.id, "mz": p.mz(), "mono_mz": p.mono_mz, "largest_mz": p.largest_mz, "charge": p.charge,
                "intensity": p.intensity, "parent": p.parent, "apex_im": run.one_over_k0(p.parent, p.scan),
            })));
            out["windows"] = json!(windows.iter().map(|w| json!({
                "frame": w.frame, "scan_begin": w.scan_begin, "scan_end": w.scan_end,
                "isolation_mz": w.isolation_mz, "isolation_width": w.isolation_width, "ce": w.collision_energy,
            })).collect::<Vec<_>>());
            let first = s.precursors.first();
            out["precursor_mz"] = json!(first.map(|p| p.mz));
            out["charge"] = json!(first.and_then(|p| p.charge));
            out["peaks"] = json!(s.mz.len());
            out["mz"] = json!(s.mz.iter().map(|&x| round5(x as f64)).collect::<Vec<_>>());
            out["intensity"] = json!(s.intensity);
        }
    }
    Ok(Reply::Json(out))
}

/// Base64 of little-endian f32 values (the slice map, in JSON)
fn base64_f32(values: &[f32]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let bytes: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
    let mut out = String::with_capacity(bytes.len() / 3 * 4 + 4);
    for chunk in bytes.chunks(3) {
        let b = [chunk[0], *chunk.get(1).unwrap_or(&0), *chunk.get(2).unwrap_or(&0)];
        let n = (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32;
        out.push(T[(n >> 18) as usize & 63] as char);
        out.push(T[(n >> 12) as usize & 63] as char);
        out.push(if chunk.len() > 1 { T[(n >> 6) as usize & 63] as char } else { '=' });
        out.push(if chunk.len() > 2 { T[n as usize & 63] as char } else { '=' });
    }
    out
}

fn selection(run: &Run, params: &HashMap<String, String>) -> Answer {
    let mz = num(params, "mz").ok_or_else(|| bad("no m/z"))?;
    let tol = num(params, "tol").unwrap_or(10.0).abs();
    let half = if params.get("unit").map(String::as_str) == Some("mda") { tol / 1000.0 } else { mz * tol * 1e-6 };
    let rt_all = (run.frames.first().map(|f| f.rt).unwrap_or(0.0), run.frames.last().map(|f| f.rt).unwrap_or(1.0));
    let rt = pair(params, "rt0", "rt1").unwrap_or(rt_all);
    let level = Level::parse(params.get("level").map(String::as_str).unwrap_or("1"));
    let size = |k: &str, d: usize| params.get(k).and_then(|v| v.parse::<usize>().ok()).unwrap_or(d);
    let traces = run
        .traces(&TraceRequest {
            windows: vec![(mz - half, mz + half)],
            level: if level == Level::All { Level::Ms1 } else { level },
            rt,
            frames: None,
            im: pair(params, "im0", "im1"),
            im_range: run.im_range,
            im_bins: size("bins", 300),
            slice: Some((size("nx", 800), size("ny", 260))),
            floor: num(params, "floor").unwrap_or(0.0) as f32,
            precursor: params.get("precursor").and_then(|v| v.parse().ok()),
            window_group: params.get("group").and_then(|v| v.parse().ok()),
        })
        .map_err(failed)?;
    let slice = traces.slice.as_ref().map(|g| {
        json!({"nx": g.nx, "ny": g.ny, "x": [rt.0, rt.1], "y": [run.im_range.0, run.im_range.1], "values": base64_f32(&g.values)})
    });
    Ok(Reply::Json(json!({
        "mz": mz, "window": [mz - half, mz + half], "rt": [rt.0, rt.1],
        "xic": {"rt": traces.rt.iter().map(|s| s / 60.0).collect::<Vec<_>>(), "y": traces.xic.first(), "frames": traces.frame_ids},
        "mobilogram": {"im": traces.im, "y": traces.mobilogram.first()},
        "slice": slice,
        "events": traces.events, "millis": traces.millis,
    })))
}

#[cfg(test)]
mod test {
    use super::*;
    use std::io::Write;

    fn get(port: u16, path: &str, host: &str, origin: Option<&str>) -> String {
        let mut s = std::net::TcpStream::connect(("127.0.0.1", port)).unwrap();
        let origin = origin.map(|o| format!("Origin: {o}\r\n")).unwrap_or_default();
        write!(s, "GET {path} HTTP/1.1\r\nHost: {host}\r\n{origin}Connection: close\r\n\r\n").unwrap();
        let mut out = String::new();
        let _ = s.read_to_string(&mut out);
        out
    }

    #[test]
    fn only_its_own_page_gets_in() {
        let server = Server::start().unwrap();
        let port = server.state.port;
        let token = server.state.token.clone();
        assert_eq!(token.len(), 32);
        let host = format!("127.0.0.1:{port}");
        // the page itself needs no token
        assert!(get(port, "/", &host, None).starts_with("HTTP/1.1 200"));
        assert!(get(port, "/app.js", &host, None).starts_with("HTTP/1.1 200"));
        // the API does
        assert!(get(port, "/api/state", &host, None).starts_with("HTTP/1.1 403"));
        assert!(get(port, &format!("/api/state?t={token}x"), &host, None).starts_with("HTTP/1.1 403"));
        assert!(get(port, &format!("/api/state?t={token}"), &host, None).starts_with("HTTP/1.1 200"));
        assert!(get(port, &format!("/api/state?t={token}"), &format!("localhost:{port}"), None).starts_with("HTTP/1.1 200"));
        // another host name (DNS rebinding) or another page's origin: refused
        assert!(get(port, &format!("/api/state?t={token}"), &format!("evil.example:{port}"), None).starts_with("HTTP/1.1 403"));
        assert!(get(port, "/", &format!("evil.example:{port}"), None).starts_with("HTTP/1.1 403"));
        assert!(get(port, &format!("/api/state?t={token}"), &host, Some("http://evil.example")).starts_with("HTTP/1.1 403"));
        assert!(get(port, &format!("/api/state?t={token}"), &host, Some(&format!("http://127.0.0.1:{port}"))).starts_with("HTTP/1.1 200"));
        let page = get(port, "/", &host, None);
        assert!(page.contains("frame-ancestors 'none'"));
        assert!(server.url(&[]).contains(&token));
    }

    #[test]
    fn an_explorer_and_nothing_else() {
        let dir = std::env::temp_dir().join(format!("xnova-explorer-route-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("explorer").join("runs")).unwrap();
        std::fs::write(dir.join("explorer.html"), "<html>the page</html>").unwrap();
        std::fs::write(dir.join("explorer").join("manifest.json"), "{}").unwrap();
        std::fs::write(dir.join("explorer").join("runs").join("part-00000.parquet"), "PAR1 PAR1").unwrap();
        std::fs::write(dir.join("results.json"), "{}").unwrap();
        let server = Server::start().unwrap();
        let (port, token) = (server.state.port, server.state.token.clone());
        let host = format!("127.0.0.1:{port}");
        let url = server.open_explorer(&dir).unwrap();
        assert!(url.ends_with("/0/explorer.html") && url.contains(&token), "{url}");
        assert_eq!(server.open_explorer(&dir).unwrap(), url, "the same folder keeps its address");
        assert!(server.open_explorer(&dir.join("explorer")).is_err(), "no explorer.html there");
        let base = format!("/explorer/{token}/0");
        let page = get(port, &format!("{base}/explorer.html"), &host, None);
        assert!(page.starts_with("HTTP/1.1 200") && page.contains("the page") && page.contains("script-src 'unsafe-inline'"), "{page}");
        let manifest = get(port, &format!("{base}/explorer/manifest.json"), &host, None);
        assert!(manifest.starts_with("HTTP/1.1 200") && manifest.contains("application/json"), "{manifest}");
        assert!(get(port, &format!("{base}/explorer/runs/part-00000.parquet"), &host, None).contains("PAR1 PAR1"));
        // the page and its folder only: not the results beside them, nothing above
        for path in [
            format!("{base}/results.json"),
            format!("{base}/explorer/../results.json"),
            format!("{base}/explorer/%2e%2e/results.json"),
            format!("{base}/explorer/..%5Cresults.json"),
            format!("{base}/explorer"),
            format!("{base}/explorer/runs"),
            format!("/explorer/{token}/1/explorer.html"),
        ] {
            assert!(get(port, &path, &host, None).starts_with("HTTP/1.1 404"), "{path}");
        }
        // another token, or another host name: refused
        assert!(get(port, &format!("/explorer/{token}x/0/explorer.html"), &host, None).starts_with("HTTP/1.1 403"));
        assert!(get(port, &format!("{base}/explorer.html"), &format!("evil.example:{port}"), None).starts_with("HTTP/1.1 403"));
        drop(server);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn base64_of_floats() {
        assert_eq!(base64_f32(&[]), "");
        assert_eq!(base64_f32(&[1.0]), "AACAPw==");
        assert_eq!(base64_f32(&[0.0, 1.0]), "AAAAAAAAgD8=");
    }

    /// Serve the viewer until stopped, for trying the page in a browser:
    /// `XNOVA_RAWVIEW_SECONDS=600 cargo test -p sage-gui serve_raw_viewer -- --ignored --nocapture`
    /// (`XNOVA_RAWVIEW_RESULTS`: a results folder opened first;
    /// `XNOVA_EXPLORER_FOLDER`: a results folder whose explorer is served)
    #[test]
    #[ignore]
    fn serve_raw_viewer() {
        let server = Server::start().unwrap();
        let mut extra = Vec::new();
        if let Some(folder) = std::env::var_os("XNOVA_RAWVIEW_RESULTS") {
            let id = server.open_results(Path::new(&folder)).unwrap();
            extra.push(("results", id.to_string()));
        }
        println!("{}", server.url(&extra));
        if let Some(folder) = std::env::var_os("XNOVA_EXPLORER_FOLDER") {
            println!("{}", server.open_explorer(Path::new(&folder)).unwrap());
        }
        let seconds: u64 = std::env::var("XNOVA_RAWVIEW_SECONDS").ok().and_then(|s| s.parse().ok()).unwrap_or(300);
        std::thread::sleep(std::time::Duration::from_secs(seconds));
    }
}
