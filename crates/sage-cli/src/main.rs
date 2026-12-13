use clap::{value_parser, Arg, ArgMatches, Command, ValueHint};
use rayon::ThreadPoolBuilder;
use sage_cli::alloc::{Allocator, Switchable};
use sage_cli::input::Input;
use sage_cli::memory::{gib, MemoryGuard};
use sage_cli::runner::Runner;

/// mimalloc or the system's allocator, chosen with `--allocator` (see `alloc.rs`)
#[global_allocator]
static GLOBAL: Switchable = Switchable;

/// The computer: operating system, processor and memory
fn log_system() {
    use sysinfo::{CpuExt, SystemExt};
    let mut system = sysinfo::System::new();
    system.refresh_cpu();
    system.refresh_memory();
    let cpu = system.cpus().first().map(|c| c.brand().trim().to_string()).unwrap_or_default();
    let os = system.long_os_version().unwrap_or_else(|| std::env::consts::OS.to_string());
    // every processor group (Windows has at most 64 logical CPUs in a group)
    let groups = match sage_core::parallel::processor_groups() {
        1 => String::new(),
        n => format!(" in {n} processor groups"),
    };
    log::info!(
        "system: {os}, {cpu} ({} logical CPUs{groups}), {:.1} GB RAM",
        sage_core::parallel::logical_cpus(),
        gib(system.total_memory())
    );
}

fn main() -> anyhow::Result<()> {
    env_logger::Builder::default()
        .filter_level(log::LevelFilter::Error)
        .parse_env(env_logger::Env::default().filter_or("SAGE_LOG", "error,sage=info"))
        .init();

    run(cli().get_matches())
}

/// sage.exe's command line
fn cli() -> Command {
    Command::new("sage")
        .version(clap::crate_version!())
        .author("Michael Lazear <michaellazear92@gmail.com>")
        .about("\u{1F52E} Sage \u{1F9D9} - Proteomics searching so fast it feels like magic!")
        .arg(
            Arg::new("parameters")
                .required_unless_present_any(["gpu-info", "explorer"])
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Path to configuration parameters (JSON file)")
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("mzml_paths")
                .num_args(1..)
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Paths to mzML files to process. Overrides mzML files listed in the \
                     configuration file.",
                )
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("fasta")
                .short('f')
                .long("fasta")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Path to FASTA database. Overrides the FASTA file \
                     specified in the configuration file.",
                )
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("output_directory")
                .short('o')
                .long("output_directory")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Path where search and quant results will be written. \
                     Overrides the directory specified in the configuration file.",
                )
                .value_hint(ValueHint::DirPath),
        )
        .arg(
            Arg::new("batch-size")
                .long("batch-size")
                .value_parser(value_parser!(u16).range(1..))
                .help("Number of files to load and search in parallel (default = # of CPUs/2)")
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("parquet")
                .long("parquet")
                .action(clap::ArgAction::SetTrue)
                .help("Write search output in parquet format instead of tsv"),
        )
        .arg(
            Arg::new("annotate-matches")
                .long("annotate-matches")
                .action(clap::ArgAction::SetTrue)
                .help("Write matched fragments output file."),
        )
        .arg(
            Arg::new("write-pin")
                .long("write-pin")
                .action(clap::ArgAction::SetTrue)
                .help("Write percolator-compatible `.pin` output files"),
        )
        .arg(
            Arg::new("write-report")
                .long("write-report")
                .action(clap::ArgAction::SetTrue)
                .help("Write `.html` report file"),
        )
        .arg(
            Arg::new("explorer")
                .long("explorer")
                .value_name("RESULTS_FOLDER")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .value_hint(ValueHint::DirPath)
                .help(
                    "Write the results explorer (explorer.html) for a results folder searched \
                     before, from its results.json and tables, and exit",
                ),
        )
        .arg(
            Arg::new("no-explorer")
                .long("no-explorer")
                .action(clap::ArgAction::SetTrue)
                .help("Do not write the results explorer (explorer.html) at the end of the search"),
        )
        .arg(
            Arg::new("write-annotator")
                .long("write-annotator")
                .action(clap::ArgAction::SetTrue)
                .help(
                    "Write `results.annotator.csv` / `crosslinks.annotator.csv` to view annotated \
                     spectra in Annotator (github.com/snijderlab/annotator)",
                ),
        )
        .arg(
            Arg::new("send-usage-statistics")
                .long("send-usage-statistics")
                .action(clap::ArgAction::SetTrue)
                .help(
                    "Send Sage's developers an anonymous usage report after the search (telemetry.lazear.org): \
                     the version, database size, numbers of files and spectra, run time, whether LFQ, TMT \
                     or Parquet output is used, and the operating system, memory and CPU count. Off unless given",
                ),
        )
        .arg(
            // Sage's opt-out, from when the report was sent by default (up to
            // XNova 2.5.0): still accepted, and it wins over --send-usage-statistics
            Arg::new("disable-telemetry")
                .long("disable-telemetry-i-dont-want-to-improve-sage")
                .action(clap::ArgAction::SetTrue)
                .hide(true),
        )
        .arg(
            Arg::new("threads")
                .long("threads")
                .value_parser(value_parser!(u16).range(1..))
                .help("Maximum number of CPU threads to use (default = all logical CPUs)")
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("gpu-info")
                .long("gpu-info")
                .action(clap::ArgAction::SetTrue)
                .help("Report whether this build can use a GPU, list the adapters it sees, and exit"),
        )
        .arg(
            Arg::new("gpu")
                .long("gpu")
                .help(
                    "The GPU of the gpu / auto crosslink backends: its name as --gpu-info lists it, part of it \
                     (\"RTX 5000\"), or #N for the N-th it lists. Default: the one the driver ranks fastest",
                )
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("max-memory")
                .long("max-memory")
                .value_parser(value_parser!(f64))
                .help("Stop the search when sage.exe uses more memory than this, in GB (also max_memory_gb)")
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("estimate")
                .long("estimate")
                .action(clap::ArgAction::SetTrue)
                .help("Print the size of the database the search would build (peptides, fragments, memory) and exit"),
        )
        .arg(
            Arg::new("allocator")
                .long("allocator")
                .value_parser(["mimalloc", "system"])
                .default_value("mimalloc")
                .help(
                    "Memory allocator: mimalloc, or the operating system's. On Windows, reading Bruker \
                     timsTOF files on many threads slows down in the system's allocator as the search goes on",
                ),
        )
        .arg(
            Arg::new("stack-size")
                .long("stack-size")
                .value_parser(value_parser!(u32).range(1..))
                .help("Set Rayon worker thread stack size in MiB (default: 2 MiB)")
                .value_hint(ValueHint::Other),
        )
        .help_template(
            "{usage-heading} {usage}\n\n\
             {about-with-newline}\n\
             Written by {author-with-newline}Version {version}\n\n\
             {all-args}{after-help}",
        )
}

/// Whether to send Sage's developers the anonymous usage report: only when
/// asked for, and never with Sage's old opt-out
fn send_usage_statistics(matches: &ArgMatches) -> bool {
    matches.get_flag("send-usage-statistics") && !matches.get_flag("disable-telemetry")
}

fn run(matches: ArgMatches) -> anyhow::Result<()> {
    let allocator = matches
        .get_one::<String>("allocator")
        .and_then(|name| Allocator::parse(name))
        .unwrap_or(Allocator::Mimalloc);
    sage_cli::alloc::select(allocator);

    if matches.get_flag("gpu-info") {
        gpu_info();
        return Ok(());
    }

    if let Some(folder) = matches.get_one::<String>("explorer") {
        let path = sage_cli::explorer::rebuild(std::path::Path::new(folder))?;
        println!("{}", path.display());
        return Ok(());
    }

    let stack_size_mib = matches.get_one::<u32>("stack-size").copied().unwrap_or(2);
    let stack_size_bytes = stack_size_mib as usize * 1024 * 1024;
    log::trace!(
        "setting Rayon worker thread stack size to {} MiB",
        stack_size_mib
    );
    // all the logical CPUs, every processor group counted (num_cpus and Rust
    // count only the group the program starts in: 64 of a 256-thread CPU)
    let threads = matches
        .get_one::<u16>("threads")
        .map(|&n| n as usize)
        .unwrap_or_else(sage_core::parallel::logical_cpus);
    log::info!("using {} CPU thread(s)", threads);
    log::info!("memory allocator: {}", allocator.name());
    log_system();
    // a progress line every 15 s about any step that runs that long
    let _heartbeat = sage_cli::progress::Heartbeat::start();
    let mut pool = ThreadPoolBuilder::new().stack_size(stack_size_bytes).num_threads(threads);
    // several processor groups: each worker thread is placed in one, spread
    // evenly, so that more than 64 threads run on every group's processors
    // (Windows before 11 / Server 2022 keeps a program's threads in one group)
    let groups = sage_core::parallel::processor_groups();
    if groups > 1 {
        pool = pool.start_handler(move |index| {
            sage_core::parallel::spread_thread(index, threads);
        });
        log::info!("the {threads} threads are spread over the {groups} processor groups");
    }
    pool.build_global().expect("configure Rayon pool");

    let parallel = matches
        .get_one::<u16>("batch-size")
        .map(|&n| n as usize)
        .unwrap_or_else(|| (threads / 2).max(1));

    let parquet = matches.get_one::<bool>("parquet").copied().unwrap_or(false);
    let send_telemetry = send_usage_statistics(&matches);

    let estimate = matches.get_flag("estimate");
    let max_memory = matches.get_one::<f64>("max-memory").copied();

    let gpu = matches.get_one::<String>("gpu").cloned();
    let input = Input::from_arguments(matches)?;
    let mut parameters = input.build()?;
    // the GPU belongs to the computer, not to the configuration
    if let (Some(gpu), Some(crosslink)) = (gpu, parameters.crosslink.as_mut()) {
        crosslink.gpu_device = Some(gpu);
    }

    if estimate {
        return print_estimate(&mut parameters, parallel);
    }

    // the limit given on the command line, else the configuration's
    let limit = max_memory.filter(|gb| *gb > 0.0).or(parameters.max_memory_gb);
    if let Some(gb) = limit {
        log::info!("memory limit: {:.2} GB", gb);
    }
    let guard = MemoryGuard::start(limit);

    let runner = Runner::new(parameters, parallel)?;
    let tel = runner.run(parallel, parquet)?;
    log::info!("peak memory use: {:.2} GB", gib(guard.peak_bytes()));
    drop(guard);

    if send_telemetry {
        tel.send();
    }

    Ok(())
}

/// `--estimate`: the database the search would build, counted without
/// building it, and the spectrum files it would read
fn print_estimate(parameters: &mut sage_cli::input::Search, parallel: usize) -> anyhow::Result<()> {
    let fasta = sage_cli::runner::read_protein_databases(&mut parameters.database)?;
    let e = parameters.database.estimate(&fasta);
    let files = parameters.mzml_paths.len();
    let on_disk = sage_cli::memory::spectra_bytes(&parameters.mzml_paths);
    println!("database estimate (counted without building it; an upper bound, as the search merges duplicate forms):");
    println!("  proteins: {}", e.proteins);
    println!("  peptide forms (targets and decoys): {} ({} decoys)", e.peptides, e.decoys);
    println!("  fragments indexed: {}", e.fragments);
    println!("  database memory: about {:.2} GB", gib(e.bytes));
    println!(
        "  spectrum files: {} ({:.2} GB on disk), read {} at a time (--batch-size)",
        files,
        gib(on_disk),
        parallel.min(files.max(1))
    );
    if parameters.crosslink.is_some() {
        println!("  crosslink search: the candidate pairs are formed per spectrum and are not counted here");
    }
    Ok(())
}

/// `--gpu-info`: one `key: value` line per fact, for people and for sage-gui
fn gpu_info() {
    #[cfg(feature = "gpu")]
    {
        println!("gpu-support: yes");
        for adapter in sage_core::crosslink_gpu::adapters() {
            println!("gpu-adapter: {adapter}");
        }
    }
    #[cfg(not(feature = "gpu"))]
    println!("gpu-support: no (rebuild with `cargo build --release --features gpu`)");
}

#[cfg(test)]
mod test {
    use super::*;

    /// The usage report for Sage's developers is off unless asked for; Sage's
    /// old opt-out is still accepted, and it wins
    #[test]
    fn usage_statistics_only_when_asked_for() {
        let send = |args: &[&str]| send_usage_statistics(&cli().try_get_matches_from(args).expect("parsed"));
        assert!(!send(&["sage", "config.json"]), "off by default");
        assert!(send(&["sage", "config.json", "--send-usage-statistics"]));
        assert!(!send(&["sage", "config.json", "--disable-telemetry-i-dont-want-to-improve-sage"]));
        assert!(!send(&[
            "sage",
            "config.json",
            "--send-usage-statistics",
            "--disable-telemetry-i-dont-want-to-improve-sage"
        ]));
    }
}
