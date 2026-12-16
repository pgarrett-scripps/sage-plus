use clap::{value_parser, Arg, Command, ValueHint};
use rayon::ThreadPoolBuilder;
use sage_cli::api::{JobOptions, SageRunner};
use sage_cli::events::{CancellationToken, EventEmitter, EventKind};
use sage_cli::input::Input;
use std::fs::File;
use std::io::BufWriter;

fn main() -> anyhow::Result<()> {
    env_logger::Builder::default()
        .filter_level(log::LevelFilter::Error)
        .parse_env(env_logger::Env::default().filter_or("SAGE_LOG", "error,sage=info"))
        .init();

    let matches = Command::new("sage")
        .version(clap::crate_version!())
        .author("Sage Plus maintainers; Sage by Michael Lazear <michaellazear92@gmail.com>")
        .about("\u{1F52E} Sage \u{1F9D9} - Proteomics searching so fast it feels like magic!")
        .arg(
            Arg::new("parameters")
                .required_unless_present_any(["write-config-schema", "write-config"])
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Path to configuration parameters (JSON file)")
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("write-config")
                .long("write-config")
                .num_args(1..=2)
                .value_names(["NAME", "PATH"])
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .conflicts_with("write-config-schema")
                .help(
                    "Write the starting configuration NAME to PATH, or to stdout without PATH. \
                     An existing PATH is replaced only with --overwrite. \
                     `--write-config list` names the presets",
                )
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("write-config-schema")
                .long("write-config-schema")
                .value_name("PATH")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Write the Sage JSON configuration schema to PATH, or '-' for stdout")
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("mzml_paths")
                .num_args(1..)
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Paths to mzML, mzMLb, MGF, Bruker TDF, or Thermo RAW files to process. Overrides files listed in the \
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
            Arg::new("overwrite")
                .long("overwrite")
                .action(clap::ArgAction::SetTrue)
                .help("Replace known Sage artifacts in an existing local output directory"),
        )
        .arg(
            Arg::new("batch-size")
                .long("batch-size")
                .value_parser(value_parser!(u16).range(1..))
                .help(
                    "Number of files to load and search at once; overrides `batch_size` from the configuration file (default = # of CPUs/2)",
                )
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("dia")
                .long("dia")
                .value_parser(["off", "pseudo"])
                .help(
                    "DIA search mode; overrides `dia.mode` from the configuration file. \
                     `pseudo` searches MS1-anchored pseudo-MS2 spectra built from co-eluting fragment hills.",
                )
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("annotate-matches")
                .long("annotate-matches")
                .action(clap::ArgAction::SetTrue)
                .help("Write matched fragments output file."),
        )
        .arg(
            Arg::new("spectral-library")
                .long("spectral-library")
                .action(clap::ArgAction::SetTrue)
                .help("Write an empirical spectral library using configured/default settings."),
        )
        .arg(
            Arg::new("write-pin")
                .long("write-pin")
                .action(clap::ArgAction::SetTrue)
                .help("Write percolator-compatible `.pin` output files"),
        )
        .arg(
            Arg::new("localize")
                .long("localize")
                .action(clap::ArgAction::SetTrue)
                .help("Compute PTM site localization and write site-level reports"),
        )
        .arg(
            Arg::new("write-report")
                .long("write-report")
                .action(clap::ArgAction::SetTrue)
                .help("Write `.html` report file"),
        )
        .arg(
            Arg::new("disable-telemetry")
                .long("disable-telemetry-i-dont-want-to-improve-sage")
                .action(clap::ArgAction::SetTrue)
                .hide(true),
        )
        .arg(
            Arg::new("threads")
                .long("threads")
                .value_name("N")
                .value_parser(value_parser!(usize))
                .help(
                    "Number of worker threads; overrides `threads` from the configuration file \
                     (default: all cores, or RAYON_NUM_THREADS when set)",
                )
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("stack-size")
                .long("stack-size")
                .value_parser(value_parser!(u32).range(1..))
                .help("Set Rayon worker thread stack size in MiB (default: 2 MiB)")
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("max-memory")
                .long("max-memory")
                .value_parser(value_parser!(f64))
                .help(
                    "Override `max_memory_gb` from the parameter file. Sage aborts \
                     if its measured memory reaches this many GiB; 0 disables the limit.",
                )
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("events-jsonl")
                .long("events-jsonl")
                .value_name("PATH")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Stream versioned JSONL job events to PATH (use '-' for stdout)")
                .value_hint(ValueHint::FilePath),
        )
        .arg(Arg::new("preview-modifications").long("preview-modifications")
            .value_name("PEPTIDE").conflicts_with_all(["validate-only", "write-config-schema"])
            .help("Print eligible modification sites and bounded peptide variants as JSON"))
        .arg(Arg::new("preview-protein").long("preview-protein").value_name("ACCESSION").requires_all(["preview-modifications", "preview-start"]))
        .arg(Arg::new("preview-start").long("preview-start").value_name("POSITION").value_parser(value_parser!(u32).range(1..)).requires_all(["preview-modifications", "preview-protein"]))
        .arg(Arg::new("preview-before").long("preview-before").value_name("RESIDUES").requires("preview-modifications")
            .help("Protein residues immediately before the preview peptide, for motif sites"))
        .arg(Arg::new("preview-after").long("preview-after").value_name("RESIDUES").requires("preview-modifications")
            .help("Protein residues immediately after the preview peptide, for motif sites"))
        .arg(Arg::new("peptide-position").long("peptide-position")
            .requires("preview-modifications").default_value("internal")
            .value_parser(["internal", "nterm", "cterm", "full"])
            .help("Protein boundary context for the preview peptide"))
        .arg(Arg::new("preview-limit").long("preview-limit")
            .requires("preview-modifications").default_value("100")
            .value_parser(value_parser!(u32).range(1..=10000))
            .help("Maximum variants returned by the modification preview"))
        .arg(
            Arg::new("estimate")
                .long("estimate")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("validate-only")
                .help(
                    "Print a rough database memory estimate and exit without searching. \
                     Estimates never stop a run; `max_memory_gb` is enforced on measured memory",
                ),
        )
        .arg(
            Arg::new("validate-only")
                .long("validate-only")
                .action(clap::ArgAction::SetTrue)
                .help("Validate the configuration and overrides without running a search"),
        )
        .help_template(
            "{usage-heading} {usage}\n\n\
             {about-with-newline}\n\
             Written by {author-with-newline}Version {version}\n\n\
             {all-args}{after-help}",
        )
        .subcommand_negates_reqs(true)
        .args_conflicts_with_subcommands(true)
        .subcommand(
            Command::new("diagnose")
                .about(
                    "Run the findings checks on an existing output directory and write \
                     findings.json there (see docs/findings.md)",
                )
                .arg(
                    Arg::new("output_directory")
                        .required(true)
                        .value_parser(clap::builder::NonEmptyStringValueParser::new())
                        .help("A Sage output directory (holds run-summary.json)")
                        .value_hint(ValueHint::DirPath),
                )
                .arg(
                    Arg::new("output")
                        .long("output")
                        .value_name("PATH")
                        .value_parser(clap::builder::NonEmptyStringValueParser::new())
                        .help("Write findings to PATH, or '-' for stdout, instead of <output_directory>/findings.json")
                        .value_hint(ValueHint::FilePath),
                ),
        )
        .get_matches();

    if let Some(("diagnose", arguments)) = matches.subcommand() {
        let directory = std::path::PathBuf::from(
            arguments
                .get_one::<String>("output_directory")
                .expect("required"),
        );
        let sources = sage_cli::findings::read_directory(&directory)?;
        let findings = sage_cli::findings::diagnose(&sources, clap::crate_version!());
        let bytes = serde_json::to_vec_pretty(&findings)?;
        match arguments.get_one::<String>("output").map(String::as_str) {
            Some("-") => {
                use std::io::Write;
                std::io::stdout().write_all(&bytes)?;
                println!();
            }
            Some(path) => std::fs::write(path, bytes)?,
            None => std::fs::write(directory.join(sage_cli::findings::FINDINGS_FILE), bytes)?,
        }
        let summary = findings.summary();
        eprintln!(
            "findings: {} error, {} warning, {} info; {} checks run, {} skipped",
            summary.error,
            summary.warning,
            summary.info,
            findings.checks_run.len(),
            findings.checks_skipped.len()
        );
        return Ok(());
    }

    if let Some(path) = matches.get_one::<String>("write-config-schema") {
        let schema = sage_cli::config_schema::generate_config_schema();
        if path == "-" {
            print!("{schema}");
        } else {
            std::fs::write(path, schema)?;
        }
        return Ok(());
    }

    if let Some(mut values) = matches.get_many::<String>("write-config") {
        let name = values.next().expect("NAME is required");
        sage_cli::config_presets::write(
            name,
            values.next().map(String::as_str),
            matches.get_flag("overwrite"),
        )?;
        return Ok(());
    }

    if let Some(sequence) = matches.get_one::<String>("preview-modifications") {
        let path = matches
            .get_one::<String>("parameters")
            .expect("config path is required");
        let config = std::fs::read_to_string(path)?;
        let position = matches.get_one::<String>("peptide-position").unwrap();
        let limit = *matches.get_one::<u32>("preview-limit").unwrap() as usize;
        let context = matches.get_one::<String>("preview-protein").map(|protein| {
            (
                protein.as_str(),
                *matches.get_one::<u32>("preview-start").unwrap(),
            )
        });
        let flank = |name: &str| matches.get_one::<String>(name).map_or("", String::as_str);
        let preview = sage_cli::modification_preview::preview_with_flanks(
            &config,
            sequence,
            position,
            limit,
            context,
            (flank("preview-before"), flank("preview-after")),
        )?;
        println!("{}", serde_json::to_string_pretty(&preview)?);
        return Ok(());
    }

    let validate_only = matches
        .get_one::<bool>("validate-only")
        .copied()
        .unwrap_or(false);
    let estimate_only = matches.get_flag("estimate");
    let events = match matches.get_one::<String>("events-jsonl") {
        Some(path) if path == "-" => EventEmitter::from_writer(std::io::stdout()),
        Some(path) => EventEmitter::from_writer(BufWriter::new(File::create(path)?)),
        None => EventEmitter::disabled(),
    };

    let stack_size_mib = matches.get_one::<u32>("stack-size").copied().unwrap_or(2);
    let input = match Input::from_arguments(matches) {
        Ok(input) => input,
        Err(error) => {
            events.emit(EventKind::JobFailed {
                message: error.to_string(),
            });
            return Err(error);
        }
    };

    // Build the global pool before any parallel work. `input.threads` already
    // holds `--threads` over the configured `threads`; when neither is set
    // Rayon falls back to RAYON_NUM_THREADS, then to every core.
    log::trace!(
        "setting Rayon worker thread stack size to {} MiB",
        stack_size_mib
    );
    let mut pool = ThreadPoolBuilder::new().stack_size(stack_size_mib as usize * 1024 * 1024);
    if let Some(threads) = input.threads {
        pool = pool.num_threads(threads);
    }
    pool.build_global().expect("configure Rayon pool");
    log::info!("using {} worker threads", rayon::current_num_threads());

    let parallel = input
        .batch_size
        .unwrap_or_else(sage_cli::input::default_batch_size);
    let runner = SageRunner::new(
        input,
        JobOptions {
            parallel,
            events,
            cancellation: CancellationToken::default(),
            terminate_on_memory_limit: true,
        },
    );

    if estimate_only {
        print!("{}", runner.estimate()?);
        return Ok(());
    }

    if validate_only {
        runner.validate()?;
        eprintln!("configuration is valid");
        return Ok(());
    }

    runner.run()?;
    Ok(())
}
