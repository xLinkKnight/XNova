//! The explorer's data as Parquet files: `explorer/` in the results folder,
//! beside `explorer.html`, each table a Delta Lake table of one file
//! (`<table>/part-00000.parquet` and its `_delta_log`), with a
//! `manifest.json` that names them. Any Parquet reader opens them (DuckDB,
//! pandas, polars, R's arrow, Spark), Delta Lake readers open each folder as
//! a table, and the page reads them itself when an experiment is too large
//! for one file.
//!
//! Plain Parquet the page can read: data pages version 1, PLAIN values,
//! nulls as definition levels, no dictionaries or statistics; text tables
//! gzip-compressed (the browser decompresses gzip), quantities uncompressed.

use super::{tables::Values, Data};
use parquet::basic::{Compression, GzipLevel, LogicalType, Repetition, Type as Physical};
use parquet::data_type::{ByteArray, ByteArrayType, DoubleType, FloatType, Int32Type};
use parquet::file::properties::{EnabledStatistics, WriterProperties, WriterVersion};
use parquet::file::writer::SerializedFileWriter;
use parquet::schema::types::Type;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

/// Rows in one row group
const ROWS_PER_GROUP: usize = 1_000_000;
/// The data file of every table
pub const PART: &str = "part-00000.parquet";

/// A table's column
pub enum Col {
    Str(Vec<Option<String>>),
    F64(Vec<f64>),
    F32(Vec<f32>),
    I32(Vec<i32>),
}

impl Col {
    fn len(&self) -> usize {
        match self {
            Col::Str(v) => v.len(),
            Col::F64(v) => v.len(),
            Col::F32(v) => v.len(),
            Col::I32(v) => v.len(),
        }
    }
    fn delta_type(&self) -> &'static str {
        match self {
            Col::Str(_) => "string",
            Col::F64(_) => "double",
            Col::F32(_) => "float",
            Col::I32(_) => "integer",
        }
    }
}

/// Named columns of equal length
#[derive(Default)]
pub struct Frame {
    pub names: Vec<String>,
    pub cols: Vec<Col>,
}

impl Frame {
    pub fn push(&mut self, name: &str, col: Col) {
        // Delta Lake allows no ` ,;{}()\n\t=` in column names; each name once
        let mut name: String = name.chars().map(|c| if " ,;{}()\n\t=".contains(c) { '_' } else { c }).collect();
        if name.is_empty() {
            name = "_".into();
        }
        let base = name.clone();
        let mut k = 2;
        while self.names.contains(&name) {
            name = format!("{base}_{k}");
            k += 1;
        }
        self.names.push(name);
        self.cols.push(col);
    }
    fn rows(&self) -> usize {
        self.cols.first().map_or(0, Col::len)
    }
}

fn text(v: &[String]) -> Col {
    Col::Str(v.iter().map(|s| Some(s.clone())).collect())
}

/// A table of the page (`tables::Table`) as a frame
fn table_frame(t: &super::tables::Table) -> Frame {
    let mut f = Frame::default();
    for c in &t.columns {
        let col = match &c.values {
            Values::Text(v) => text(v),
            Values::Num(v) => Col::F64(v.clone()),
        };
        f.push(c.name, col);
    }
    f
}

/// Write a frame as `<dir>/part-00000.parquet` with its Delta Lake log; the
/// file's size in bytes
pub fn write_table(dir: &Path, frame: &Frame, compress: bool) -> anyhow::Result<u64> {
    std::fs::create_dir_all(dir)?;
    let path = dir.join(PART);
    write_parquet(&path, frame, compress)?;
    let size = std::fs::metadata(&path)?.len();
    delta_log(dir, frame, size)?;
    Ok(size)
}

fn write_parquet(path: &Path, frame: &Frame, compress: bool) -> anyhow::Result<()> {
    let mut fields = Vec::with_capacity(frame.cols.len());
    for (name, col) in frame.names.iter().zip(&frame.cols) {
        let builder = match col {
            Col::Str(_) => Type::primitive_type_builder(name, Physical::BYTE_ARRAY).with_logical_type(Some(LogicalType::String)),
            Col::F64(_) => Type::primitive_type_builder(name, Physical::DOUBLE),
            Col::F32(_) => Type::primitive_type_builder(name, Physical::FLOAT),
            Col::I32(_) => Type::primitive_type_builder(name, Physical::INT32),
        };
        fields.push(Arc::new(builder.with_repetition(Repetition::OPTIONAL).build()?));
    }
    let schema = Arc::new(Type::group_type_builder("explorer").with_fields(fields).build()?);
    let props = Arc::new(
        WriterProperties::builder()
            .set_writer_version(WriterVersion::PARQUET_1_0)
            .set_compression(if compress { Compression::GZIP(GzipLevel::default()) } else { Compression::UNCOMPRESSED })
            .set_dictionary_enabled(false)
            .set_statistics_enabled(EnabledStatistics::None)
            .set_created_by(format!("XNova {}", env!("CARGO_PKG_VERSION")))
            .build(),
    );
    let file = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut writer = SerializedFileWriter::new(file, schema, props)?;
    let rows = frame.rows();
    let mut start = 0;
    loop {
        let end = (start + ROWS_PER_GROUP).min(rows);
        let mut group = writer.next_row_group()?;
        let mut c = 0;
        while let Some(mut column) = group.next_column()? {
            match &frame.cols[c] {
                Col::F64(v) => {
                    let (values, defs) = present(&v[start..end], |x| x.is_finite());
                    column.typed::<DoubleType>().write_batch(&values, Some(&defs), None)?;
                }
                Col::F32(v) => {
                    let (values, defs) = present(&v[start..end], |x| x.is_finite());
                    column.typed::<FloatType>().write_batch(&values, Some(&defs), None)?;
                }
                Col::I32(v) => {
                    let defs = vec![1i16; end - start];
                    column.typed::<Int32Type>().write_batch(&v[start..end], Some(&defs), None)?;
                }
                Col::Str(v) => {
                    let mut values = Vec::with_capacity(end - start);
                    let mut defs = Vec::with_capacity(end - start);
                    for s in &v[start..end] {
                        match s {
                            Some(s) => {
                                values.push(ByteArray::from(s.as_str()));
                                defs.push(1i16);
                            }
                            None => defs.push(0),
                        }
                    }
                    column.typed::<ByteArrayType>().write_batch(&values, Some(&defs), None)?;
                }
            }
            column.close()?;
            c += 1;
        }
        group.close()?;
        start = end;
        if start >= rows {
            break;
        }
    }
    writer.close()?;
    Ok(())
}

/// The values that are there, and each row's definition level
fn present<T: Copy>(v: &[T], is: impl Fn(&T) -> bool) -> (Vec<T>, Vec<i16>) {
    let mut values = Vec::with_capacity(v.len());
    let defs = v
        .iter()
        .map(|x| {
            if is(x) {
                values.push(*x);
                1
            } else {
                0
            }
        })
        .collect();
    (values, defs)
}

/// A random version-4 UUID (from the clock and a counter: a table's id)
fn uuid() -> String {
    use std::hash::{Hash, Hasher};
    static COUNT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    let n = COUNT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let mut bytes = [0u8; 16];
    for (half, salt) in [(0usize, 0x9E37u64), (8, 0x7F4A)] {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        (nanos, n, salt, std::process::id()).hash(&mut h);
        bytes[half..half + 8].copy_from_slice(&h.finish().to_le_bytes());
    }
    bytes[6] = (bytes[6] & 0x0f) | 0x40;
    bytes[8] = (bytes[8] & 0x3f) | 0x80;
    let hex: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
    format!("{}-{}-{}-{}-{}", &hex[..8], &hex[8..12], &hex[12..16], &hex[16..20], &hex[20..])
}

/// `_delta_log/00000000000000000000.json`: the table as one Parquet file
fn delta_log(dir: &Path, frame: &Frame, size: u64) -> anyhow::Result<()> {
    let fields: Vec<Value> = frame
        .names
        .iter()
        .zip(&frame.cols)
        .map(|(n, c)| json!({"name": n, "type": c.delta_type(), "nullable": true, "metadata": {}}))
        .collect();
    let schema = json!({"type": "struct", "fields": fields}).to_string();
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(0);
    let lines = [
        json!({"commitInfo": {"timestamp": now, "operation": "WRITE", "operationParameters": {"mode": "Overwrite"}, "engineInfo": format!("XNova {}", env!("CARGO_PKG_VERSION"))}}),
        json!({"protocol": {"minReaderVersion": 1, "minWriterVersion": 2}}),
        json!({"metaData": {"id": uuid(), "format": {"provider": "parquet", "options": {}}, "schemaString": schema, "partitionColumns": [], "configuration": {}, "createdTime": now}}),
        json!({"add": {"path": PART, "partitionValues": {}, "size": size, "modificationTime": now, "dataChange": true}}),
    ];
    let log = dir.join("_delta_log");
    // a table written again starts its log again
    let _ = std::fs::remove_dir_all(&log);
    std::fs::create_dir_all(&log)?;
    let body: Vec<String> = lines.iter().map(|l| l.to_string()).collect();
    std::fs::write(log.join("00000000000000000000.json"), body.join("\n") + "\n")?;
    Ok(())
}

/// The tables an earlier search wrote in `folder`, which this one may not
/// write again (another quantification, no sites): XNova's own table folders
/// only (a part file and a Delta log), never through a link or junction
fn clear_old_tables(folder: &Path) {
    let real_dir = |p: &Path| std::fs::symlink_metadata(p).map(|m| m.is_dir()).unwrap_or(false);
    let ours = |p: &Path| real_dir(p) && p.join(PART).is_file() && real_dir(&p.join("_delta_log"));
    let mut old = Vec::new();
    for parent in [folder.to_path_buf(), folder.join("datasets")] {
        if !real_dir(&parent) {
            continue;
        }
        for entry in std::fs::read_dir(&parent).into_iter().flatten().flatten() {
            if ours(&entry.path()) {
                old.push(entry.path());
            }
        }
    }
    for path in old {
        let _ = std::fs::remove_dir_all(path);
    }
}

/// Every table of the page's data in `folder` (`explorer/`), and its
/// `manifest.json`; the files written
pub fn write_all(folder: &Path, data: &Data) -> anyhow::Result<usize> {
    clear_old_tables(folder);
    std::fs::create_dir_all(folder)?;
    let mut tables: BTreeMap<&str, String> = BTreeMap::new();
    let mut files = 0;
    let mut put = |name: &'static str, frame: &Frame, compress: bool, tables: &mut BTreeMap<&str, String>| -> anyhow::Result<()> {
        write_table(&folder.join(name), frame, compress)?;
        tables.insert(name, format!("{name}/{PART}"));
        files += 1;
        Ok(())
    };

    // runs: what the files recorded, and each run's QC metrics
    let mut runs = Frame::default();
    let r = &data.runs;
    let s = |f: &dyn Fn(&super::Run) -> Option<String>| Col::Str(r.iter().map(f).collect());
    let n = |f: &dyn Fn(&super::Run) -> Option<f64>| Col::F64(r.iter().map(|x| f(x).unwrap_or(f64::NAN)).collect());
    runs.push("file", s(&|x| Some(x.file.clone())));
    runs.push("path", s(&|x| Some(x.path.clone())));
    runs.push("acquired", s(&|x| x.meta.acquired.clone()));
    runs.push("instrument", s(&|x| x.meta.instrument.clone()));
    runs.push("serial", s(&|x| x.meta.serial.clone()));
    runs.push("software", s(&|x| x.meta.software.clone()));
    runs.push("method_name", s(&|x| x.meta.method_name.clone()));
    runs.push("sample_id", s(&|x| x.meta.sample_id.clone()));
    runs.push("vial", s(&|x| x.meta.vial.clone()));
    runs.push("injection_volume", n(&|x| x.meta.injection_volume));
    runs.push("ms1", n(&|x| x.meta.ms1.map(|v| v as f64)));
    runs.push("ms2", n(&|x| x.meta.ms2.map(|v| v as f64)));
    runs.push("spectra", n(&|x| x.meta.spectra.map(|v| v as f64)));
    runs.push("rt_end", n(&|x| x.meta.rt_end));
    runs.push("ms1_tic", n(&|x| x.meta.ms1_tic));
    runs.push("ms1_it", n(&|x| x.meta.ms1_it));
    runs.push("ms2_it", n(&|x| x.meta.ms2_it));
    runs.push("faims", s(&|x| Some(x.meta.faims.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(";")).filter(|s| !s.is_empty())));
    runs.push("method", n(&|x| x.method.map(|m| m as f64)));
    let mut keys: Vec<&str> = r.iter().flat_map(|x| x.metrics.keys().copied()).collect();
    keys.sort_unstable();
    keys.dedup();
    for k in &keys {
        runs.push(&format!("metric_{k}"), Col::F64(r.iter().map(|x| x.metrics.get(k).copied().unwrap_or(f64::NAN)).collect()));
    }
    put("runs", &runs, true, &mut tables)?;

    // each run's MS1 total ion current
    let mut tic = Frame::default();
    let (mut run, mut minutes, mut value) = (Vec::new(), Vec::new(), Vec::new());
    for (i, x) in r.iter().enumerate() {
        for p in &x.meta.tic {
            run.push(i as i32);
            minutes.push(p[0]);
            value.push(p[1]);
        }
    }
    if !run.is_empty() {
        tic.push("run", Col::I32(run));
        tic.push("minutes", Col::F32(minutes));
        tic.push("tic", Col::F32(value));
        put("tic", &tic, true, &mut tables)?;
    }

    // samples and their design
    let mut samples = Frame::default();
    let sm = &data.samples;
    let st = |f: &dyn Fn(&super::Sample) -> String| Col::Str(sm.iter().map(|x| Some(f(x))).collect());
    samples.push("name", st(&|x| x.name.clone()));
    samples.push("condition", st(&|x| x.condition.clone()));
    samples.push("bio_rep", st(&|x| x.bio_rep.clone()));
    samples.push("batch", st(&|x| x.batch.clone()));
    samples.push("kind", st(&|x| x.kind.clone()));
    samples.push("plex", st(&|x| x.plex.clone()));
    samples.push("channel", st(&|x| x.channel.clone()));
    samples.push("role", st(&|x| x.role.clone()));
    samples.push("fraction", st(&|x| x.fraction.clone()));
    samples.push("runs", st(&|x| x.runs.iter().map(|r| r.to_string()).collect::<Vec<_>>().join(";")));
    put("samples", &samples, true, &mut tables)?;

    for (name, t) in [("proteins", &data.proteins), ("peptides", &data.peptides), ("crosslinks", &data.crosslinks), ("sites", &data.sites)] {
        if let Some(t) = t {
            put(name, &table_frame(t), true, &mut tables)?;
        }
    }

    // the proteins: names, genes, organisms, lengths and sequences
    let mut info = Frame::default();
    let pi = &data.protein_info;
    info.push("id", Col::Str(pi.keys().map(|k| Some(k.clone())).collect()));
    info.push("gene", Col::Str(pi.values().map(|v| Some(v.gene.clone())).collect()));
    info.push("description", Col::Str(pi.values().map(|v| Some(v.description.clone())).collect()));
    info.push("organism", Col::Str(pi.values().map(|v| Some(v.organism.clone())).collect()));
    info.push("length", Col::I32(pi.values().map(|v| v.length as i32).collect()));
    info.push("sequence", Col::Str(pi.values().map(|v| Some(v.sequence.clone()).filter(|s| !s.is_empty())).collect()));
    put("protein_info", &info, true, &mut tables)?;

    // the quantities: a column per sample, missing values as nulls
    let mut datasets = Vec::new();
    for d in &data.datasets {
        let mut f = Frame::default();
        f.push("id", text(&d.ids));
        f.push("protein", text(&d.protein));
        let extra: Vec<&str> = d.extra.keys().copied().collect();
        for (k, v) in &d.extra {
            f.push(k, text(v));
        }
        let first = f.names.len();
        let m = d.samples.len();
        for (j, sample) in d.samples.iter().enumerate() {
            f.push(sample, Col::F32((0..d.ids.len()).map(|i| d.values[i * m + j]).collect()));
        }
        let dir = format!("datasets/{}", d.id);
        write_table(&folder.join(&dir), &f, false)?;
        files += 1;
        datasets.push(json!({
            "id": d.id, "label": d.label, "level": d.level, "scale": d.scale, "quant": d.quant, "source": d.source,
            "samples": d.samples, "columns": &f.names[first..], "extra": extra, "rows": d.ids.len(), "path": format!("{dir}/{PART}"),
        }));
    }

    let manifest = json!({
        "schema": super::SCHEMA, "xnova": data.xnova, "created": data.created, "experiment": data.experiment,
        "settings": data.settings, "qc": data.qc, "methods": data.methods, "notes": data.notes, "diagnostics": data.diagnostics,
        "tables": tables, "datasets": datasets,
        "about": "Each folder is a Delta Lake table of one Parquet file; the page reads these files when the experiment is too large to hold in explorer.html. DuckDB: SELECT * FROM 'explorer/proteins/*.parquet' or delta_scan('explorer/proteins').",
    });
    std::fs::write(folder.join("manifest.json"), serde_json::to_vec_pretty(&manifest)?)?;
    Ok(files)
}

#[cfg(test)]
mod test {
    use super::*;

    /// Read every table of an explorer folder back with the parquet crate,
    /// value by value, and check each Delta log against its file:
    /// `XNOVA_PARQUET_CHECK=<results folder>/explorer cargo test --release -p sage-cli check_an_explorer_folder -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn check_an_explorer_folder() {
        use parquet::file::reader::{FileReader, SerializedFileReader};
        let folder = std::path::PathBuf::from(std::env::var_os("XNOVA_PARQUET_CHECK").expect("set XNOVA_PARQUET_CHECK"));
        let manifest: Value = serde_json::from_slice(&std::fs::read(folder.join("manifest.json")).unwrap()).unwrap();
        let mut paths: Vec<String> = manifest["tables"].as_object().unwrap().values().map(|v| v.as_str().unwrap().to_string()).collect();
        paths.extend(manifest["datasets"].as_array().unwrap().iter().map(|d| d["path"].as_str().unwrap().to_string()));
        for p in paths {
            let file = folder.join(&p);
            let reader = SerializedFileReader::new(std::fs::File::open(&file).unwrap()).unwrap();
            let meta = reader.metadata().file_metadata().clone();
            let names: Vec<String> = meta.schema_descr().columns().iter().map(|c| c.name().to_string()).collect();
            let (mut rows, mut values) = (0i64, 0usize);
            for row in reader.get_row_iter(None).unwrap() {
                values += row.unwrap().get_column_iter().count();
                rows += 1;
            }
            assert_eq!(rows, meta.num_rows(), "{p}");
            assert_eq!(values, rows as usize * names.len(), "{p}");
            // the Delta log: one commit adding this file, at its size, with its columns
            let log: Vec<Value> = std::fs::read_to_string(file.parent().unwrap().join("_delta_log").join("00000000000000000000.json"))
                .unwrap()
                .lines()
                .map(|l| serde_json::from_str(l).unwrap())
                .collect();
            let add = log.iter().find_map(|a| a.get("add")).unwrap();
            assert_eq!(add["path"], PART);
            assert_eq!(add["size"].as_u64().unwrap(), std::fs::metadata(&file).unwrap().len(), "{p}");
            let meta_action = log.iter().find_map(|a| a.get("metaData")).unwrap();
            let schema: Value = serde_json::from_str(meta_action["schemaString"].as_str().unwrap()).unwrap();
            let fields: Vec<&str> = schema["fields"].as_array().unwrap().iter().map(|f| f["name"].as_str().unwrap()).collect();
            assert_eq!(fields, names, "{p}");
            println!("{p}: {rows} rows x {} columns, Delta log agrees", names.len());
        }
    }

    #[test]
    fn old_tables_go_and_nothing_else() {
        let dir = std::env::temp_dir().join(format!("xnova-old-tables-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let table = |p: &Path| {
            std::fs::create_dir_all(p.join("_delta_log")).unwrap();
            std::fs::write(p.join(PART), "PAR1").unwrap();
        };
        table(&dir.join("sites"));
        table(&dir.join("datasets").join("tmt_proteins"));
        // not XNova's: a folder of the user's, a file, a folder holding a part file only
        std::fs::create_dir_all(dir.join("mine")).unwrap();
        std::fs::write(dir.join("mine").join("notes.txt"), "keep").unwrap();
        std::fs::write(dir.join("notes.txt"), "keep").unwrap();
        std::fs::create_dir_all(dir.join("datasets").join("partial")).unwrap();
        std::fs::write(dir.join("datasets").join("partial").join(PART), "PAR1").unwrap();
        clear_old_tables(&dir);
        assert!(!dir.join("sites").exists() && !dir.join("datasets").join("tmt_proteins").exists());
        assert!(dir.join("mine").join("notes.txt").is_file() && dir.join("notes.txt").is_file());
        assert!(dir.join("datasets").join("partial").join(PART).is_file());
        clear_old_tables(&dir.join("missing"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn names_are_safe_for_delta() {
        let mut f = Frame::default();
        f.push("H 1 (rep=2)", Col::I32(vec![1]));
        f.push("H_1__rep_2_", Col::I32(vec![1]));
        assert_eq!(f.names, ["H_1__rep_2_", "H_1__rep_2__2"]);
    }

    #[test]
    fn a_uuid_is_version_4() {
        let u = uuid();
        assert_eq!(u.len(), 36);
        assert_eq!(&u[14..15], "4");
        assert!(matches!(&u[19..20], "8" | "9" | "a" | "b"), "{u}");
        assert_ne!(u, uuid());
    }

    /// A table written and its log: the file starts and ends with PAR1, the
    /// log names it with its size
    #[test]
    fn a_table_and_its_delta_log() {
        let dir = std::env::temp_dir().join(format!("xnova-parquet-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut f = Frame::default();
        f.push("name", Col::Str(vec![Some("a".into()), None, Some("c".into())]));
        f.push("x", Col::F64(vec![1.5, f64::NAN, -2.0]));
        f.push("y", Col::F32(vec![f32::NAN, 2.5, 3.5]));
        f.push("n", Col::I32(vec![1, 2, 3]));
        let size = write_table(&dir, &f, true).unwrap();
        let bytes = std::fs::read(dir.join(PART)).unwrap();
        assert_eq!(bytes.len() as u64, size);
        assert_eq!(&bytes[..4], b"PAR1");
        assert_eq!(&bytes[bytes.len() - 4..], b"PAR1");
        let log = std::fs::read_to_string(dir.join("_delta_log").join("00000000000000000000.json")).unwrap();
        let lines: Vec<Value> = log.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[3]["add"]["path"], PART);
        assert_eq!(lines[3]["add"]["size"], size);
        let schema: Value = serde_json::from_str(lines[2]["metaData"]["schemaString"].as_str().unwrap()).unwrap();
        assert_eq!(schema["fields"][2]["type"], "float");
        // read back with the parquet crate's own reader
        use parquet::file::reader::{FileReader, SerializedFileReader};
        let reader = SerializedFileReader::new(std::fs::File::open(dir.join(PART)).unwrap()).unwrap();
        assert_eq!(reader.metadata().file_metadata().num_rows(), 3);
        let rows: Vec<String> = reader.get_row_iter(None).unwrap().map(|r| r.unwrap().to_string()).collect();
        assert_eq!(rows[1], "{name: null, x: null, y: 2.5, n: 2}");
        std::fs::remove_dir_all(&dir).ok();
    }
}
