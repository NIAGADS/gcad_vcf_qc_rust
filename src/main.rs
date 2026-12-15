//! VCF QC Analysis Tool - Command-line interface and orchestration.
//!
//! This is the main entry point for the VCF QC analysis tool. It handles:
//! - Command-line argument parsing with clap
//! - TOML configuration file loading and merging with CLI arguments
//! - VCF file processing (whole-file or region-based with indexed queries)
//! - Orchestration of QC analysis, TSV output, and filtered VCF generation
//!
//! The tool applies configurable DP/GQ filters to genotypes, masks failing genotypes,
//! recalculates INFO fields (AN, AC, AF), and generates comprehensive QC statistics.

// Use mimalloc as the global allocator for better performance with many small allocations
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

mod types;
mod qc;
mod vcf_io;
mod tsv_io;
mod pedigree;
mod mendelian;
mod sav_io;
mod variant_reader;
mod flash_vcf;
mod double_buffer_writer;
mod indexed_bgzf_writer;
mod instrumentation;
mod s3_upload;
mod varoco_qc;
mod split;

use anyhow::{Context, Result};
use clap::Parser;
use rust_htslib::bcf::{self, Read};
use std::path::{Path, PathBuf};
use std::time::Instant;
use std::io::Write;
use url::Url;
use env_logger::Builder;
use log::LevelFilter;

use types::{Config, QcThresholds, SampleStats, ChromosomeCache};
use qc::{process_unified_variant, bcf_record_to_unified_variant, is_chrx_chromosome, ChrXContext, ChrXMode, GRCH38_CHRX_LENGTH};
use vcf_io::{check_index_exists, parse_region, StreamingVcfWriter, check_compression_tools, UnifiedVcfWriter};
use tsv_io::{create_tsv_writer, write_tsv_batch, write_sample_summary};
use pedigree::Pedigree;
use mendelian::{check_mendelian_errors_biallelic, check_mendelian_errors_multiallelic, count_mendelian_pairs_fast, write_mendelian_header, write_mendelian_error, check_mendelian_errors_biallelic_unified, check_mendelian_errors_multiallelic_unified, count_mendelian_pairs_unified, check_mendelian_errors_biallelic_fast, count_mendelian_pairs_indexed, apply_counter_updates};
use std::collections::HashSet;
use std::fs::File;
use sav_io::SavReader;
use variant_reader::{VariantReader, parse_region_string};
use flash_vcf::TheFlashVcfReaderParallel;
use instrumentation::{Timing, Phase, TimingAccumulator, Stopwatch};

/// VCF QC Analysis Tool
#[derive(Parser, Debug)]
#[command(
    author,
    version = env!("FULL_VERSION"),
    about,
    long_about = None,
    args_conflicts_with_subcommands = true,
    subcommand_negates_reqs = true
)]
struct Args {
    #[command(subcommand)]
    command: Option<Command>,

    /// Input VCF.gz file (use --vcf or --sav, not both)
    #[arg(short, long, conflicts_with = "sav", required_unless_present = "sav")]
    vcf: Option<PathBuf>,

    /// Input SAV file (use --vcf or --sav, not both)
    #[arg(long, conflicts_with = "vcf", required_unless_present = "vcf")]
    sav: Option<PathBuf>,

    /// Output directory for all generated files (default: current directory)
    #[arg(short, long, default_value = ".")]
    output_dir: PathBuf,

    /// Disable VCF.gz output generation
    #[arg(long, default_value_t = false)]
    no_output_vcf: bool,

    /// Minimum depth (DP) threshold
    #[arg(long, default_value_t = 10)]
    min_dp: i32,

    /// Minimum genotype quality (GQ) threshold
    #[arg(long, default_value_t = 20)]
    min_gq: i32,

    /// High depth threshold
    #[arg(long, default_value_t = 500)]
    high_dp: i32,

    /// Optional config file (TOML format)
    #[arg(short, long)]
    config: Option<PathBuf>,

    /// Maximum missing rate threshold (for both CallBad and RecommendedDrop calculation)
    #[arg(long, default_value_t = 0.2)]
    max_missing_rate: f64,

    /// Region to analyze (format: chr:start-end, e.g., chr9:131969269-131970340)
    /// Requires the VCF to have an adjacent index file (.tbi or .csi)
    #[arg(long)]
    region: Option<String>,

    /// Number of compression threads for VCF output (default: 1)
    /// Benchmarks show single-threaded ISA-L compression is optimal
    /// Set to 0 for auto-detect (uses all cores) or higher values to experiment
    #[arg(long, default_value_t = 1)]
    compression_threads: usize,

    /// Log output to a file with optional log level (format: <file-path> or <file-path>=<level>)
    /// Levels: error, warn, info (default), debug, trace
    /// Examples: --log output.log, --log=output.log, --log output.log=debug
    #[arg(long, value_name = "FILE[=LEVEL]")]
    log: Option<String>,

    /// Create log file in output directory at error level
    /// Log file will be created at <output_dir>/run.log
    #[arg(long, conflicts_with = "log")]
    log_error: bool,

    /// Create log file in output directory at warn level
    /// Log file will be created at <output_dir>/run.log
    #[arg(long, conflicts_with_all = ["log", "log_error"])]
    log_warn: bool,

    /// Create log file in output directory at info level
    /// Log file will be created at <output_dir>/run.log
    #[arg(long, conflicts_with_all = ["log", "log_error", "log_warn"])]
    log_info: bool,

    /// Create log file in output directory at debug level
    /// Log file will be created at <output_dir>/run.log
    #[arg(long, conflicts_with_all = ["log", "log_error", "log_warn", "log_info"])]
    log_debug: bool,

    /// Create log file in output directory at trace level
    /// Log file will be created at <output_dir>/run.log
    #[arg(long, conflicts_with_all = ["log", "log_error", "log_warn", "log_info", "log_debug"])]
    log_trace: bool,

    /// Optional sample list file (one sample name per line)
    /// Only samples in this list will be included in the analysis
    #[arg(long)]
    sample_list: Option<PathBuf>,

    /// Generate compact VCF containing only GT (genotype) FORMAT field
    /// Outputs both full VCF (all FORMAT fields) and compact VCF (GT only) in parallel
    #[arg(long)]
    make_compact: bool,

    /// Pedigree file (tab-separated) for Mendelian error checking. With a header row, columns are found by name (SampleID, ADSP_FamID/FamID/FID/family_id, father, mother, sex); without one: SampleID col 1, family col 2, father col 4, mother col 5, sex col 6. Sex: 0=male, 1=female
    #[arg(long)]
    fam_file: Option<PathBuf>,

    /// Enable chrX hemizygosity mode - requires FAM file for sex determination
    /// Males (sex=0) with heterozygous genotypes will be flagged as invalid,
    /// set to missing, and excluded from AF calculations
    /// Males count as hemizygous on all of chrX, including the pseudoautosomal regions, where they
    /// have two copies: use --par-aware instead
    #[arg(long, requires = "fam_file")]
    chrx: bool,

    /// Like --chrx, but males are diploid in the chrX pseudoautosomal regions PAR1 and PAR2
    /// (GRCh38 only): records there are counted like autosomal ones. Use it instead of --chrx;
    /// it has no effect on other chromosomes. Requires a FAM file for sex determination
    #[arg(long, requires = "fam_file")]
    par_aware: bool,

    /// Use the flash reader for faster VCF parsing
    /// Uses ISA-L for BGZF decompression in a background thread and SIMD for parsing
    /// Supports VCF output via ISA-L compression (local or S3)
    #[arg(long)]
    flash: bool,

    /// No longer needed: --flash always reads in a background thread (since v0.5.0).
    /// Still accepted with --flash so existing commands keep working; to be removed in a later release.
    #[arg(long, requires = "flash")]
    parallel_io: bool,

    /// Parse VCF records on N threads (with --flash). Records keep their file order, so the
    /// outputs are the same for any N. Speeds up a single run on a host with idle cores; split
    /// runs whose jobs already fill the host's cores gain nothing
    #[arg(
        long,
        value_name = "N",
        default_value_t = 1,
        requires = "flash",
        value_parser = parse_thread_count
    )]
    parse_threads: usize,

    /// Output VCF directly to S3 (format: s3://bucket/path/file.vcf.gz)
    /// Uses ISA-L compression and AWS Transfer Manager for high-throughput uploads
    /// Note: Requires AWS credentials to be configured via environment or IAM role
    #[arg(long, value_name = "S3_URI")]
    output_s3: Option<String>,

    /// Companion qc.parquet file(s) of a varoco-masked export (repeatable, in VCF order)
    /// Default: discovered next to the VCF (<vcf>.qc.parquet or <vcf>.shard_*.qc.parquet)
    #[arg(long, value_name = "PATH", action = clap::ArgAction::Append, requires = "flash")]
    qc_parquet: Vec<PathBuf>,

    /// Parquet file mapping sample_idx to sample name for a varoco-masked export
    /// Default: the mapping is inferred from the companions
    #[arg(long, value_name = "PATH", requires = "flash")]
    sample_map: Option<PathBuf>,

    /// Enable verbose output (instrumentation and timing details)
    /// When enabled, shows detailed timing breakdowns for I/O, parsing, and processing
    #[arg(long, default_value_t = false)]
    verbose: bool,
}

/// `--parse-threads`: a whole number of at least 1.
fn parse_thread_count(value: &str) -> Result<usize, String> {
    match value.parse::<usize>() {
        Ok(0) => Err("must be at least 1".to_string()),
        Ok(n) => Ok(n),
        Err(_) => Err(format!("'{value}' is not a whole number")),
    }
}

/// Options for automatic log file creation in output directory
#[derive(Debug, Clone, Copy)]
enum AutoLogLevel {
    Error,
    Warn,
    Info,
    Debug,
    Trace,
}

impl AutoLogLevel {
    fn to_level_filter(self) -> LevelFilter {
        match self {
            AutoLogLevel::Error => LevelFilter::Error,
            AutoLogLevel::Warn => LevelFilter::Warn,
            AutoLogLevel::Info => LevelFilter::Info,
            AutoLogLevel::Debug => LevelFilter::Debug,
            AutoLogLevel::Trace => LevelFilter::Trace,
        }
    }
}

/// Parse log argument and configure logging
/// Accepts formats: "file.log", "file.log=info", "file.log=debug", etc.
/// If verbose is false, default log level is Warn (suppress instrumentation output)
/// If verbose is true, default log level is Info (show instrumentation output)
fn configure_logging(
    log_arg: Option<&String>,
    auto_log_level: Option<AutoLogLevel>,
    output_dir: &Path,
    verbose: bool,
) -> Result<()> {
    let mut builder = Builder::new();

    // Determine log file path and level from either --log or --log-{level} flags
    let log_config: Option<(PathBuf, LevelFilter)> = if let Some(log_spec) = log_arg {
        // Parse the log argument - format: "file.log" or "file.log=level"
        let (log_file, log_level) = if let Some((file, level)) = log_spec.split_once('=') {
            // Parse the log level
            let level_filter = match level.to_lowercase().as_str() {
                "error" => LevelFilter::Error,
                "warn" => LevelFilter::Warn,
                "info" => LevelFilter::Info,
                "debug" => LevelFilter::Debug,
                "trace" => LevelFilter::Trace,
                _ => return Err(anyhow::anyhow!(
                    "Invalid log level '{}'. Valid levels: error, warn, info, debug, trace",
                    level
                )),
            };
            (file, level_filter)
        } else {
            // No level specified, default based on verbose flag
            let default_level = if verbose { LevelFilter::Info } else { LevelFilter::Warn };
            (log_spec.as_str(), default_level)
        };
        Some((PathBuf::from(log_file), log_level))
    } else if let Some(level) = auto_log_level {
        // Auto log level specified - create run.log in output directory
        let log_path = output_dir.join("run.log");
        Some((log_path, level.to_level_filter()))
    } else {
        None
    };

    if let Some((log_path, log_level)) = log_config {
        // Create parent directories if they don't exist
        if let Some(parent) = log_path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)
                    .context(format!("Failed to create log directory: {:?}", parent))?;
            }
        }

        let log_file_handle = std::fs::File::create(&log_path)
            .context(format!("Failed to create log file: {:?}", log_path))?;

        builder
            .filter_level(log_level)
            .target(env_logger::Target::Pipe(Box::new(log_file_handle)))
            .init();
    } else {
        // No log file specified
        // Default log level: Warn (suppresses Info messages like instrumentation)
        // With --verbose: Info level (shows instrumentation)
        let default_level = if verbose { LevelFilter::Info } else { LevelFilter::Warn };
        builder
            .filter_level(default_level)
            .init();
    }

    Ok(())
}

fn load_config(config_path: Option<&PathBuf>) -> Result<Option<Config>> {
    if let Some(path) = config_path {
        let content = std::fs::read_to_string(path)
            .context(format!("Failed to read config file: {:?}", path))?;
        let config: Config = toml::from_str(&content)
            .context("Failed to parse config file")?;
        Ok(Some(config))
    } else {
        Ok(None)
    }
}

fn merge_config(args: &Args, config: Option<Config>) -> QcThresholds {
    let config = config.unwrap_or(Config {
        min_dp: None,
        min_gq: None,
        high_dp: None,
        max_missing_rate: None,
    });

    let max_missing_rate = config.max_missing_rate.unwrap_or(args.max_missing_rate);
    let callrate_threshold = 1.0 - max_missing_rate;

    QcThresholds {
        min_dp: config.min_dp.unwrap_or(args.min_dp),
        min_gq: config.min_gq.unwrap_or(args.min_gq),
        high_dp: config.high_dp.unwrap_or(args.high_dp),
        callrate_threshold,
        max_missing_rate,
    }
}

/// Helper function to determine if a path is a remote URL
fn is_remote_url(path: &Path) -> bool {
    if let Some(path_str) = path.to_str() {
        path_str.starts_with("s3://")
            || path_str.starts_with("gs://")
            || path_str.starts_with("http://")
            || path_str.starts_with("https://")
    } else {
        false
    }
}

/// Load sample list from a text file (one sample name per line)
/// Returns a HashSet of sample names for efficient lookup
fn load_sample_list(sample_list_path: &PathBuf) -> Result<HashSet<String>> {
    let content = std::fs::read_to_string(sample_list_path)
        .context(format!("Failed to read sample list file: {:?}", sample_list_path))?;

    let samples: HashSet<String> = content
        .lines()
        .map(|line| line.trim().to_string())
        .filter(|line| !line.is_empty())  // Skip empty lines
        .collect();

    if samples.is_empty() {
        return Err(anyhow::anyhow!(
            "Sample list file is empty or contains only whitespace: {:?}",
            sample_list_path
        ));
    }

    Ok(samples)
}

/// Match provided sample list against VCF samples and return indices of matching samples
/// Returns (matching_indices, matching_count) where matching_indices[i] is true if sample i should be included
fn match_samples(
    requested_samples: &HashSet<String>,
    vcf_header: &bcf::header::HeaderView,
) -> Result<(Vec<bool>, usize)> {
    let vcf_samples: Vec<String> = vcf_header
        .samples()
        .iter()
        .map(|s| String::from_utf8_lossy(s).to_string())
        .collect();

    let mut matching_indices = vec![false; vcf_samples.len()];
    let mut matching_count = 0;

    for (idx, vcf_sample) in vcf_samples.iter().enumerate() {
        if requested_samples.contains(vcf_sample) {
            matching_indices[idx] = true;
            matching_count += 1;
        }
    }

    // If no samples matched, return an error
    if matching_count == 0 {
        let requested_list: Vec<&String> = requested_samples.iter().take(10).collect();
        let vcf_list: Vec<&String> = vcf_samples.iter().take(10).collect();

        return Err(anyhow::anyhow!(
            "No matching samples found!\nRequested samples (showing first 10): {:?}\nVCF samples (showing first 10): {:?}",
            requested_list,
            vcf_list
        ));
    }

    log::info!("Matched {} out of {} requested samples", matching_count, requested_samples.len());
    log::info!("VCF contains {} total samples", vcf_samples.len());

    Ok((matching_indices, matching_count))
}

/// Validate and prepare the output directory
fn validate_output_dir(output_dir: &PathBuf) -> Result<()> {
    // Check if the path exists
    if output_dir.exists() {
        // If it exists, verify it's a directory
        if !output_dir.is_dir() {
            return Err(anyhow::anyhow!(
                "Output path exists but is not a directory: {:?}",
                output_dir
            ));
        }

        // Check if the directory is writable by attempting to create a temporary file
        let test_file = output_dir.join(".write_test_tmp");
        match std::fs::File::create(&test_file) {
            Ok(_) => {
                // Clean up the test file
                let _ = std::fs::remove_file(&test_file);
                Ok(())
            }
            Err(e) => Err(anyhow::anyhow!(
                "Output directory is not writable: {:?}. Error: {}",
                output_dir,
                e
            )),
        }
    } else {
        // Directory doesn't exist, try to create it
        std::fs::create_dir_all(output_dir)
            .context(format!("Failed to create output directory: {:?}", output_dir))
    }
}

impl Args {
    /// `--par-aware` wins when `--chrx` is given too.
    fn chrx_mode(&self) -> ChrXMode {
        if self.par_aware {
            ChrXMode::ParAware
        } else if self.chrx {
            ChrXMode::Hemizygous
        } else {
            ChrXMode::Off
        }
    }
}

/// Name and length of each contig in an htslib header.
fn htslib_contigs(header: &bcf::header::HeaderView) -> Vec<(String, Option<u64>)> {
    header
        .header_records()
        .into_iter()
        .filter_map(|record| match record {
            bcf::header::HeaderRecord::Contig { values, .. } => Some((
                values.get("ID")?.clone(),
                values.get("length").and_then(|length| length.parse().ok()),
            )),
            _ => None,
        })
        .collect()
}

/// `--par-aware` has the PAR coordinates of GRCh38 only. The header's chrX length is checked at the
/// start, and a file without one gets a warning at its first chrX record.
struct ParBuildCheck {
    unknown: bool,
}

impl ParBuildCheck {
    /// An error if `mode` is PAR-aware and the header gives chrX another length than GRCh38's.
    fn new(mode: ChrXMode, contigs: &[(String, Option<u64>)]) -> Result<Self> {
        if mode != ChrXMode::ParAware {
            return Ok(Self { unknown: false });
        }
        let chrx = contigs
            .iter()
            .filter(|(name, _)| is_chrx_chromosome(name))
            .find_map(|(name, length)| length.map(|length| (name, length)));
        match chrx {
            Some((name, length)) if length != GRCH38_CHRX_LENGTH => anyhow::bail!(
                "--par-aware needs a GRCh38 VCF: its header gives {name} a length of {length}, and \
                 GRCh38 chrX is {GRCH38_CHRX_LENGTH} long"
            ),
            found => Ok(Self { unknown: found.is_none() }),
        }
    }

    /// Call for every record.
    fn see(&mut self, chrom: &str) {
        if self.unknown && is_chrx_chromosome(chrom) {
            log::warn!(
                "--par-aware: the VCF header gives no length for chrX, so the genome build cannot be checked; assuming GRCh38"
            );
            self.unknown = false;
        }
    }
}

/// Sex of each sample in `sample_names` (the samples being processed) for `mode`; `None` when it
/// is off.
fn build_chrx_context(
    mode: ChrXMode,
    pedigree: Option<&Pedigree>,
    sample_names: &[String],
) -> Result<Option<ChrXContext>> {
    match mode {
        ChrXMode::Off => return Ok(None),
        ChrXMode::Hemizygous => log::warn!(
            "--chrx counts males as hemizygous in the chrX pseudoautosomal regions too, where they have two copies; use --par-aware instead"
        ),
        ChrXMode::ParAware => {}
    }
    // clap requires --fam-file with both flags
    let pedigree = pedigree.context("--chrx and --par-aware need --fam-file for the sample sex")?;
    let (sex, unknown_count) = pedigree.build_sex_index(sample_names);
    if unknown_count > 0 {
        log::warn!("ChrX mode: {} samples are not in FAM file. These samples will be treated as female (diploid).", unknown_count);
    }
    let context = match mode {
        ChrXMode::ParAware => ChrXContext::par_aware(sex),
        _ => ChrXContext::new(sex),
    };
    log::info!(
        "ChrX mode enabled: {} males, {} females; males {}",
        context.male_count(),
        context.sample_sex.len() - context.male_count(),
        match mode {
            ChrXMode::ParAware => "diploid in PAR1 and PAR2 (GRCh38), hemizygous on the rest of chrX",
            _ => "hemizygous on all of chrX",
        }
    );
    Ok(Some(context))
}

fn log_listed_children(pedigree: &Pedigree) {
    log::info!(
        "Sample list: {} listed children with a listed parent",
        pedigree.get_children_with_parents().len()
    );
}

/// Process variants from a VCF reader (generic over IndexedReader and Reader)
/// This function handles the common variant processing logic for both indexed and regular readers
#[allow(clippy::too_many_arguments)]
fn process_variants<R: Read>(
    reader: &mut R,
    output_tsv: &PathBuf,
    output_vcf: &PathBuf,
    output_vcf_compact: Option<&PathBuf>,
    output_mendelian: &PathBuf,
    thresholds: &QcThresholds,
    args: &Args,
    program_info: &vcf_io::ProgramInfo,
    requested_samples: &Option<HashSet<String>>,
    timing: &Timing,
) -> Result<(usize, Vec<SampleStats>, Option<Pedigree>)> {
    // Initialize sample statistics from header
    let header = reader.header();

    // Match samples if sample list was provided
    let sample_filter: Option<Vec<bool>> = if let Some(ref requested) = requested_samples {
        let (filter, _count) = match_samples(requested, header)?;
        Some(filter)
    } else {
        None
    };

    let sample_names: Vec<String> = header.samples()
        .iter()
        .map(|s| String::from_utf8_lossy(s).to_string())
        .collect();
    let mut sample_stats_vec = SampleStats::from_names(&sample_names);

    // Load pedigree if FAM file is provided
    let mut pedigree_mut: Option<Pedigree> = if let Some(ref fam_path) = args.fam_file {
        log::info!("Loading pedigree from FAM file: {:?}", fam_path);
        let mut ped = Pedigree::from_fam_file(fam_path, &sample_names)?;
        if let Some(ref filter) = sample_filter {
            // Keeps the column positions: this reader reads every sample
            ped.set_samples(sample_names.iter().enumerate().filter(|(idx, _)| filter[*idx]));
            log_listed_children(&ped);
        }
        Some(ped)
    } else {
        None
    };

    let chrx_context = build_chrx_context(args.chrx_mode(), pedigree_mut.as_ref(), &sample_names)?;
    let mut par_build = ParBuildCheck::new(args.chrx_mode(), &htslib_contigs(header))?;

    // Create Mendelian error file writer if pedigree is loaded
    let mut mendelian_writer: Option<std::io::BufWriter<File>> = if pedigree_mut.is_some() {
        let file = File::create(output_mendelian)
            .context(format!("Failed to create Mendelian error output file: {:?}", output_mendelian))?;
        let mut writer = std::io::BufWriter::new(file);
        write_mendelian_header(&mut writer)?;
        Some(writer)
    } else {
        None
    };

    // Initialize streaming VCF writer if enabled
    let mut vcf_writer = if !args.no_output_vcf {
        Some(StreamingVcfWriter::new_with_s3(
            output_vcf,
            output_vcf_compact,
            reader.header(),
            args.compression_threads,
            program_info,
            args.make_compact,
            args.output_s3.as_deref(),
        )?)
    } else {
        None
    };

    // Create TSV writer
    let mut tsv_writer = create_tsv_writer(output_tsv)?;

    // Create chromosome name cache for performance
    let mut chr_cache = ChromosomeCache::new();

    // Batch size for TSV writing (flush every 10k variants to balance I/O and memory)
    const BATCH_SIZE: usize = 10000;
    let mut record_batch = Vec::with_capacity(BATCH_SIZE);
    let mut variant_count = 0;

    let mut record = reader.empty_record();

    // Create timing accumulator for efficient per-variant timing
    let mut timing_acc = TimingAccumulator::new(timing.clone());

    loop {
        // Time VCF reading
        let read_start = Stopwatch::start();
        let read_result = reader.read(&mut record);
        timing_acc.add_vcf_read(read_start.elapsed());

        match read_result {
            Some(Ok(())) => {
                // Time QC computation
                let qc_start = Stopwatch::start();

                // Successfully read a record
                // Convert BCF record to UnifiedVariant, then process with unified function
                let unified_variant = bcf_record_to_unified_variant(&record, reader, &mut chr_cache)?;
                par_build.see(&unified_variant.chrom);
                let (mut variant_record, masked_genotypes) = process_unified_variant(
                    &unified_variant,
                    thresholds,
                    &mut sample_stats_vec,
                    sample_filter.as_ref(),
                    chrx_context.as_ref(),
                )?;

                timing_acc.add_qc(qc_start.elapsed());

                // Time VCF writing
                let vcf_write_start = Stopwatch::start();
                // Write to VCF immediately if enabled (streaming - no double read!)
                if let Some(ref mut writer) = vcf_writer {
                    writer.write_variant(&mut record, &variant_record, &masked_genotypes)?;
                }
                timing_acc.add_vcf_write(vcf_write_start.elapsed());

                // Time Mendelian error checking
                let mend_start = Stopwatch::start();
                // Check for Mendelian errors if pedigree is loaded
                if let Some(ref mut ped) = pedigree_mut {
                    // Where males are hemizygous, pass sex info to skip father-child pairs for male children
                    let chrx_sex = chrx_context
                        .as_ref()
                        .and_then(|ctx| ctx.hemizygous_sex(&unified_variant.chrom, unified_variant.pos));

                    if variant_record.mono == 0 {
                        // Check for errors in non-monomorphic variants
                        let mendelian_result = {
                            let num_alts = record.allele_count() - 1;  // Subtract reference allele
                            if num_alts == 1 {
                                // Biallelic
                                check_mendelian_errors_biallelic(&mut record, ped, thresholds, sample_filter.as_ref(), chrx_sex)?
                            } else {
                                // Multiallelic
                                check_mendelian_errors_multiallelic(&mut record, ped, thresholds, sample_filter.as_ref(), chrx_sex)?
                            }
                        };

                        // Populate Mendelian stats in variant record
                        variant_record.stats.mend_incon = mendelian_result.errors_found;
                        variant_record.stats.mend_pairs = mendelian_result.pairs_checked;
                        variant_record.stats.prop_mi = if mendelian_result.pairs_checked > 0 {
                            mendelian_result.errors_found as f64 / mendelian_result.pairs_checked as f64
                        } else {
                            -1.0
                        };

                        // Write errors to file
                        if let Some(ref mut writer) = mendelian_writer {
                            for error in &mendelian_result.error_details {
                                write_mendelian_error(writer, error)?;
                            }
                        }
                    } else {
                        // Count pairs for monomorphic variants (no errors possible)
                        let mendelian_result = count_mendelian_pairs_fast(&mut record, ped, thresholds, sample_filter.as_ref(), chrx_sex)?;
                        variant_record.stats.mend_pairs = mendelian_result.pairs_checked;
                        // mend_incon stays 0, prop_mi = 0.0 if pairs were checked
                        if mendelian_result.pairs_checked > 0 {
                            variant_record.stats.prop_mi = 0.0;
                        }
                    }
                }
                timing_acc.add_mendelian(mend_start.elapsed());

                // Add to batch for TSV output
                record_batch.push(variant_record);
                variant_count += 1;

                // Flush batch every BATCH_SIZE variants
                if record_batch.len() >= BATCH_SIZE {
                    let tsv_start = Stopwatch::start();
                    let male_count = chrx_context.as_ref().map(|ctx| ctx.male_count());
                    write_tsv_batch(&mut tsv_writer, &record_batch, thresholds, male_count)?;
                    tsv_writer.flush()?;
                    timing_acc.add_tsv_write(tsv_start.elapsed());
                    record_batch.clear();
                    log::info!("Summary for {} variants (flushed to disk)", variant_count);
                }

                // Tick accumulator to potentially flush timing data
                timing_acc.tick();
            }
            None => {
                // No more records
                break;
            }
            Some(Err(e)) => {
                return Err(anyhow::anyhow!("Error reading VCF record: {}", e));
            }
        }
    }

    // Flush any remaining accumulated timing
    timing_acc.flush();

    // Write any remaining records in batch
    if !record_batch.is_empty() {
        let tsv_start = Stopwatch::start();
        let male_count = chrx_context.as_ref().map(|ctx| ctx.male_count());
        write_tsv_batch(&mut tsv_writer, &record_batch, thresholds, male_count)?;
        timing.add(Phase::TsvWriting, tsv_start.elapsed());
        record_batch.clear();
    }
    tsv_writer.flush()?;

    // Flush Mendelian error writer if enabled
    if let Some(ref mut writer) = mendelian_writer {
        writer.flush()?;
    }

    // Finalize VCF output if enabled
    if let Some(writer) = vcf_writer {
        let finalize_start = Stopwatch::start();
        writer.finalize()?;
        timing.add(Phase::VcfWriting, finalize_start.elapsed());
    }

    // Update sample stats with Mendelian error counts from pedigree (once at the end)
    if let Some(ref ped) = pedigree_mut {
        let child_ids: Vec<String> = ped.get_children_with_parents().to_vec();
        for child_id in &child_ids {
            if let Some(idx) = ped.get_sample_index(child_id) {
                if let Some(sample) = ped.get_sample(child_id) {
                    if let Some(stats) = sample_stats_vec.get_mut(idx) {
                        stats.mend_pairs = sample.mend_pairs;
                        stats.mend_errors_vp1 = sample.mend_errors_vp1;
                        stats.mend_errors_vp2 = sample.mend_errors_vp2;
                    }
                }
            }
        }
    }

    Ok((variant_count, sample_stats_vec, pedigree_mut))
}

/// Process variants using the unified VariantReader trait
/// Now supports VCF output (local or S3) via UnifiedVcfWriter
fn process_variants_unified<R: VariantReader>(
    reader: &mut R,
    output_tsv: &PathBuf,
    output_vcf: &PathBuf,
    output_sample: &PathBuf,
    output_mendelian: &PathBuf,
    thresholds: &QcThresholds,
    region: Option<&str>,
    requested_samples: &Option<HashSet<String>>,
    pedigree: &mut Option<Pedigree>,
    chrx_mode: ChrXMode,
    timing: &Timing,
    compression_threads: usize,
    program_info: &vcf_io::ProgramInfo,
    s3_output: Option<&str>,
    no_output_vcf: bool,
    varoco_options: &varoco_qc::VarocoOptions,
) -> Result<(usize, Vec<SampleStats>)> {
    // Get initial sample count for logging
    let initial_sample_count = reader.sample_count();
    log::info!("Input file contains {} samples", initial_sample_count);

    // All header samples, before subsetting (needed to map companion sample_idx to columns)
    let full_sample_names = reader.samples();

    // Apply sample subsetting at the reader level if requested
    // This is more efficient as the reader will only parse filtered samples
    if let Some(ref requested) = requested_samples {
        let matched_samples = reader.subset_samples(requested)?;
        log::info!(
            "Sample filter: {} of {} requested samples found in input file",
            matched_samples.len(),
            requested.len()
        );
    }

    // Without VCF output the reader need not keep each record's raw samples
    if no_output_vcf {
        reader.disable_passthrough()?;
    }

    // Get sample names (now filtered if subset was applied)
    let sample_names = reader.samples();
    let sample_count = sample_names.len();

    // No separate sample_filter needed - reader handles subsetting internally
    let sample_filter: Option<Vec<bool>> = None;

    // Apply region filter if specified
    let parsed_region = match region {
        Some(region_str) => Some(parse_region_string(region_str)?),
        None => None,
    };
    if let Some((chrom, start, end)) = &parsed_region {
        let seek_start = Stopwatch::start();
        reader.set_region(chrom, *start, *end)?;
        let seek_time = seek_start.elapsed();
        timing.add(Phase::Initialization, seek_time);
        log::info!("Processing region: {}:{}-{}", chrom, start, end);
        log::info!("Region seek: {:.3}s", seek_time.as_secs_f64());
    }

    // Masked varoco exports: restore the masked genotypes from the companion qc.parquet files
    let setup_start = Stopwatch::start();
    let mut restorer = varoco_qc::prepare(
        reader,
        varoco_options,
        thresholds,
        &full_sample_names,
        &sample_names,
        parsed_region,
    )?;
    if restorer.is_some() {
        let setup_time = setup_start.elapsed();
        timing.add(Phase::Initialization, setup_time);
        log::info!("Companion setup: {:.3}s", setup_time.as_secs_f64());
    }

    // Initialize sample statistics for filtered samples
    let mut sample_stats_vec = SampleStats::from_names(&sample_names);

    // The pedigree was loaded for all samples of the file; the records hold the listed ones only
    if let (Some(ped), true) = (pedigree.as_mut(), requested_samples.is_some()) {
        ped.set_samples(sample_names.iter().enumerate());
        log_listed_children(ped);
    }

    let contigs: Vec<(String, Option<u64>)> = reader
        .header_lines()
        .iter()
        .filter_map(|line| split::parse_contig_line(line))
        .map(|(name, length)| (name.to_string(), length))
        .collect();
    let chrx_context = build_chrx_context(chrx_mode, pedigree.as_ref(), &sample_names)?;
    let mut par_build = ParBuildCheck::new(chrx_mode, &contigs)?;

    // Create Mendelian error file writer if pedigree is loaded
    let mut mendelian_writer: Option<std::io::BufWriter<File>> = if pedigree.is_some() {
        let file = File::create(output_mendelian)
            .context(format!("Failed to create Mendelian error output file: {:?}", output_mendelian))?;
        let mut writer = std::io::BufWriter::new(file);
        write_mendelian_header(&mut writer)?;
        Some(writer)
    } else {
        None
    };

    // Create TSV writer
    let mut tsv_writer = create_tsv_writer(output_tsv)?;

    // Create VCF writer if enabled (uses filtered sample names)
    let mut vcf_writer: Option<UnifiedVcfWriter> = if !no_output_vcf {
        let header_lines = reader.header_lines();
        Some(UnifiedVcfWriter::new(
            output_vcf,
            &sample_names,
            compression_threads,
            program_info,
            s3_output,
            Some(&header_lines),
        )?)
    } else {
        None
    };

    // Batch size for TSV writing
    const BATCH_SIZE: usize = 10000;
    let mut record_batch = Vec::with_capacity(BATCH_SIZE);
    let mut variant_count = 0;

    // Create timing accumulator for efficient per-variant timing
    let mut timing_acc = TimingAccumulator::new(timing.clone());

    // Read variants using the trait
    loop {
        // Time VCF reading
        let read_start = Stopwatch::start();
        let variant_opt = reader.next_variant()?;
        timing_acc.add_vcf_read(read_start.elapsed());

        let mut variant = match variant_opt {
            Some(v) => v,
            None => break,
        };

        if let Some(restorer) = restorer.as_mut() {
            let restore_start = Stopwatch::start();
            restorer.apply(&mut variant)?;
            timing_acc.add_restore(restore_start.elapsed());
        }

        // Time QC computation
        let qc_start = Stopwatch::start();
        par_build.see(&variant.chrom);
        // Process using the unified variant processor
        let (mut variant_record, masked_genotypes) = process_unified_variant(
            &variant,
            thresholds,
            &mut sample_stats_vec,
            sample_filter.as_ref(),
            chrx_context.as_ref(),
        )?;
        timing_acc.add_qc(qc_start.elapsed());

        // Write to VCF output if enabled
        if let Some(ref mut writer) = vcf_writer {
            let vcf_start = Stopwatch::start();
            writer.write_variant(&variant, &variant_record, &masked_genotypes)?;
            timing_acc.add_vcf_write(vcf_start.elapsed());
        }

        // Check for Mendelian errors if pedigree is loaded
        if let Some(ref mut ped) = pedigree {
            let mend_start = Stopwatch::start();
            // Where males are hemizygous, pass sex info to skip father-child pairs for male children
            let chrx_sex = chrx_context
                .as_ref()
                .and_then(|ctx| ctx.hemizygous_sex(&variant.chrom, variant.pos));

            if variant_record.mono == 0 {
                // Check for errors in non-monomorphic variants
                let (ploidy, gt_data) = &variant.gt;

                let (mendelian_result, counter_updates) = if variant.num_alts() == 1 {
                    // Biallelic variant - use fast indexed version
                    check_mendelian_errors_biallelic_fast(
                        ped,
                        gt_data,
                        *ploidy,
                        &variant.dp,
                        &variant.gq,
                        thresholds,
                        sample_filter.as_ref(),
                        &variant.chrom,
                        variant.pos,
                        &variant.ref_allele,
                        &variant.alt_alleles,
                        chrx_sex,
                    )
                } else {
                    // Multiallelic variant - use original unified version (returns tuple for API compat)
                    let result = check_mendelian_errors_multiallelic_unified(
                        ped,
                        gt_data,
                        *ploidy,
                        &variant.dp,
                        &variant.gq,
                        thresholds,
                        sample_filter.as_ref(),
                        &variant.chrom,
                        variant.pos,
                        &variant.ref_allele,
                        &variant.alt_alleles,
                        chrx_sex,
                    );
                    // For multiallelic, counters are already updated in the function
                    (result, mendelian::MendelianCounterUpdates::default())
                };

                // Apply counter updates for biallelic (deferred to avoid HashMap lookups in hot loop)
                if variant.num_alts() == 1 {
                    apply_counter_updates(ped, &counter_updates);
                }

                // Update variant stats with mendelian result
                variant_record.stats.mend_incon = mendelian_result.errors_found;
                variant_record.stats.mend_pairs = mendelian_result.pairs_checked;
                variant_record.stats.prop_mi = if mendelian_result.pairs_checked > 0 {
                    mendelian_result.errors_found as f64 / mendelian_result.pairs_checked as f64
                } else {
                    -1.0
                };

                // Write errors
                if let Some(ref mut mend_writer) = mendelian_writer {
                    for error in &mendelian_result.error_details {
                        write_mendelian_error(mend_writer, error)?;
                    }
                }
            } else {
                // For monomorphic variants, just count pairs (no errors possible)
                let (ploidy, gt_data) = &variant.gt;
                let (mendelian_result, counter_updates) = count_mendelian_pairs_indexed(
                    ped,
                    gt_data,
                    *ploidy,
                    &variant.dp,
                    &variant.gq,
                    thresholds,
                    sample_filter.as_ref(),
                    chrx_sex,
                );
                // Apply counter updates
                apply_counter_updates(ped, &counter_updates);
                // Update variant stats (no errors for monomorphic)
                variant_record.stats.mend_pairs = mendelian_result.pairs_checked;
                if mendelian_result.pairs_checked > 0 {
                    variant_record.stats.prop_mi = 0.0;
                }
            }
            timing_acc.add_mendelian(mend_start.elapsed());
        }

        // Free the record's sample arrays now, timed (several MB per record with ~100k samples)
        let free_start = Stopwatch::start();
        drop(masked_genotypes);
        drop(variant);
        timing_acc.add_free(free_start.elapsed());

        // Add to batch
        record_batch.push(variant_record);
        variant_count += 1;

        // Flush batch periodically
        if record_batch.len() >= BATCH_SIZE {
            let tsv_start = Stopwatch::start();
            let male_count = chrx_context.as_ref().map(|ctx| ctx.male_count());
            write_tsv_batch(&mut tsv_writer, &record_batch, thresholds, male_count)?;
            tsv_writer.flush()?;
            record_batch.clear();
            timing_acc.add_tsv_write(tsv_start.elapsed());
            log::info!("Summary for {} variants (flushed to disk)", variant_count);
        }

        // Tick accumulator to potentially flush timing data
        timing_acc.tick();
    }

    // Check that the companions were fully consumed and report what was restored
    if let Some(restorer) = restorer {
        let finish_start = Stopwatch::start();
        let summary = restorer.finish()?;
        timing.add(Phase::CompanionRestore, finish_start.elapsed());
        summary.log();
    }

    // Write any remaining records
    if !record_batch.is_empty() {
        let tsv_start = Stopwatch::start();
        let male_count = chrx_context.as_ref().map(|ctx| ctx.male_count());
        write_tsv_batch(&mut tsv_writer, &record_batch, thresholds, male_count)?;
        record_batch.clear();
        timing_acc.add_tsv_write(tsv_start.elapsed());
    }
    tsv_writer.flush()?;

    // Flush any remaining accumulated timing
    timing_acc.flush();

    // Update sample stats with Mendelian error counts from pedigree (once at the end)
    if let Some(ref ped) = pedigree {
        let child_ids: Vec<String> = ped.get_children_with_parents().to_vec();
        for child_id in &child_ids {
            if let Some(idx) = ped.get_sample_index(child_id) {
                if let Some(ped_sample) = ped.get_sample(child_id) {
                    if idx < sample_stats_vec.len() {
                        sample_stats_vec[idx].mend_pairs = ped_sample.mend_pairs;
                        sample_stats_vec[idx].mend_errors_vp1 = ped_sample.mend_errors_vp1;
                        sample_stats_vec[idx].mend_errors_vp2 = ped_sample.mend_errors_vp2;
                    }
                }
            }
        }
    }

    // Finalize VCF output if enabled
    if let Some(writer) = vcf_writer {
        let vcf_start = Stopwatch::start();
        writer.finalize()?;
        timing.add(Phase::VcfWriting, vcf_start.elapsed());
    }

    // Write sample summary with timing
    {
        let _timer = timing.scoped(Phase::SampleSummary);
        log::info!("Writing sample summary to {:?}", output_sample);
        write_sample_summary(&sample_stats_vec, output_sample, pedigree.as_ref())?;
    }

    Ok((variant_count, sample_stats_vec))
}

/// Path of the TSV listing cells the companions could not explain (masked varoco exports only).
fn unexplained_tsv_path(output_dir: &Path, region: Option<&str>) -> PathBuf {
    match region {
        Some(region) => output_dir.join(format!(
            "qc_parquet_unexplained.{}.tsv",
            region.replace([':', '-'], "_")
        )),
        None => output_dir.join("qc_parquet_unexplained.tsv"),
    }
}

/// Split-run helpers; without a subcommand the tool runs the QC as always.
#[derive(clap::Subcommand, Debug)]
enum Command {
    /// Plan a chromosome split: one --region job per varoco companion shard
    SplitPlan(split::SplitPlanArgs),
    /// Merge the outputs of the jobs of a split plan into the files of a single run
    Merge(split::MergeArgs),
}

fn run_subcommand(command: Command) -> Result<()> {
    Builder::new().filter_level(LevelFilter::Info).init();
    match command {
        Command::SplitPlan(args) => split::run_split_plan(&args),
        Command::Merge(args) => split::run_merge(&args),
    }
}

fn main() -> Result<()> {
    // Parse arguments first to get log configuration
    let args = Args::parse();
    if let Some(command) = args.command {
        return run_subcommand(command);
    }

    // Get program metadata for VCF header
    let program_name = env!("CARGO_PKG_NAME");
    let program_version = env!("FULL_VERSION");  // Includes git hash: e.g., "0.1.0-c049078"

    // Extract just the git commit hash for VCF header if available
    let git_commit = if env!("GIT_HASH") != "unknown" {
        Some(env!("GIT_HASH"))
    } else {
        None
    };

    // Construct program arguments string for VCF header
    let program_args = std::env::args().collect::<Vec<_>>().join(" ");

    // Validate output directory early (needed for auto log level flags)
    validate_output_dir(&args.output_dir)?;

    // Determine auto log level from flags
    let auto_log_level = if args.log_trace {
        Some(AutoLogLevel::Trace)
    } else if args.log_debug {
        Some(AutoLogLevel::Debug)
    } else if args.log_info {
        Some(AutoLogLevel::Info)
    } else if args.log_warn {
        Some(AutoLogLevel::Warn)
    } else if args.log_error {
        Some(AutoLogLevel::Error)
    } else {
        None
    };

    // Configure logging based on --log flag, --log-{level} flags, and --verbose
    configure_logging(args.log.as_ref(), auto_log_level, &args.output_dir, args.verbose)?;

    // Set up signal handler for graceful FIFO cleanup
    ctrlc::set_handler(move || {
        log::warn!("Received interrupt signal, cleaning up...");
        vcf_io::cleanup_all_fifos();
        std::process::exit(130); // Exit code 128 + SIGINT(2)
    })
    .context("Error setting Ctrl-C handler")?;

    // Fix SSL certificate verification for S3/HTTPS access
    // This is needed because statically-linked curl doesn't have default CA paths
    if std::env::var("CURL_CA_BUNDLE").is_err() {
        // Try common CA bundle locations in order of preference
        let ca_bundle_paths = [
            "/etc/ssl/certs/ca-certificates.crt",  // Debian/Ubuntu
            "/etc/ssl/certs/ca-bundle.crt",         // Amazon Linux/RHEL/CentOS
            "/etc/pki/tls/certs/ca-bundle.crt",     // Fedora/RHEL
            "/etc/ssl/ca-bundle.pem",                // OpenSUSE
            "/etc/ssl/cert.pem",                     // OpenBSD
            "/usr/local/share/certs/ca-root-nss.crt", // FreeBSD
        ];

        for path in &ca_bundle_paths {
            if std::path::Path::new(path).exists() {
                log::debug!("Using CA bundle: {}", path);
                std::env::set_var("CURL_CA_BUNDLE", path);
                break;
            }
        }
    }

    // Start timing
    let start_time = Instant::now();

    // Determine input file path (either --vcf or --sav)
    let (input_path, is_sav_input) = if let Some(ref vcf_path) = args.vcf {
        (vcf_path.clone(), false)
    } else if let Some(ref sav_path) = args.sav {
        (sav_path.clone(), true)
    } else {
        anyhow::bail!("Either --vcf or --sav must be specified");
    };

    // Program info for VCF header (used by all paths)
    let program_info = vcf_io::ProgramInfo {
        name: program_name,
        version: program_version,
        git_commit,
        args: &program_args,
    };

    // Handle SAV input differently from VCF
    if is_sav_input {
        // Create instrumentation timing collector for SAV path
        let timing = Timing::new();
        timing.start(Phase::Initialization);

        log::info!("Processing SAV file");

        // Construct output file paths
        let (output_tsv, output_vcf, output_sample, output_mendelian) = if let Some(ref region) = args.region {
            let sanitized_region = region.replace([':', '-'], "_");
            (
                args.output_dir.join(format!("summary.snv.{}.tsv", sanitized_region)),
                args.output_dir.join(format!("masked.{}.vcf.gz", sanitized_region)),
                args.output_dir.join(format!("summary.by-sample.{}.tsv", sanitized_region)),
                args.output_dir.join(format!("mendelian_errors.{}.tsv", sanitized_region))
            )
        } else {
            (
                args.output_dir.join("summary.snv.tsv"),
                args.output_dir.join("masked.vcf.gz"),
                args.output_dir.join("summary.by-sample.tsv"),
                args.output_dir.join("mendelian_errors.tsv")
            )
        };

        // Load config and get thresholds
        let config = load_config(args.config.as_ref())?;
        let thresholds = merge_config(&args, config);

        log::info!("Input SAV: {:?}", input_path);
        log::info!("Output directory: {:?}", args.output_dir);
        log::info!("QC Thresholds: min_dp={}, min_gq={}, high_dp={}",
            thresholds.min_dp, thresholds.min_gq, thresholds.high_dp);

        // Load sample list if provided
        let requested_samples: Option<HashSet<String>> = if let Some(ref sample_list_path) = args.sample_list {
            log::info!("Loading sample list from {:?}", sample_list_path);
            let samples = load_sample_list(sample_list_path)?;
            log::info!("Loaded {} sample names from file", samples.len());
            Some(samples)
        } else {
            None
        };

        // Open SAV file using trait-based reader
        let sav_path_str = input_path.to_str().context("Invalid SAV path")?;
        let mut reader = SavReader::new(sav_path_str)?;
        varoco_qc::reject_masked_sav(&reader.header_lines())?;

        // Load pedigree if FAM file is provided
        let mut pedigree: Option<Pedigree> = if let Some(ref fam_path) = args.fam_file {
            log::info!("Loading pedigree from FAM file: {:?}", fam_path);
            let sample_names = reader.samples();
            let ped = Pedigree::from_fam_file(fam_path, &sample_names)?;
            Some(ped)
        } else {
            None
        };

        log::info!("SAV file contains {} samples", reader.sample_count());
        log::info!("Output files:");
        log::info!("  - Variant summary: {:?}", output_tsv);
        log::info!("  - Sample summary: {:?}", output_sample);
        if args.fam_file.is_some() {
            log::info!("  - Mendelian errors: {:?}", output_mendelian);
        }
        if !args.no_output_vcf {
            if let Some(ref s3_uri) = args.output_s3 {
                log::info!("  - Masked VCF (S3): {}", s3_uri);
            } else {
                log::info!("  - Masked VCF: {:?}", output_vcf);
            }
        }

        timing.stop(Phase::Initialization);

        // Process using the unified reader
        let (variant_count, _sample_stats) = process_variants_unified(
            &mut reader,
            &output_tsv,
            &output_vcf,
            &output_sample,
            &output_mendelian,
            &thresholds,
            args.region.as_deref(),
            &requested_samples,
            &mut pedigree,
            args.chrx_mode(),
            &timing,
            args.compression_threads,
            &program_info,
            args.output_s3.as_deref(),
            args.no_output_vcf,
            &varoco_qc::VarocoOptions {
                vcf_path: None,
                qc_parquet: args.qc_parquet.clone(),
                sample_map: args.sample_map.clone(),
                unexplained_path: unexplained_tsv_path(&args.output_dir, args.region.as_deref()),
            },
        )?;

        // Calculate and display timing statistics
        let elapsed = start_time.elapsed();
        let total_seconds = elapsed.as_secs_f64();
        let variants_per_second = if total_seconds > 0.0 {
            variant_count as f64 / total_seconds
        } else {
            0.0
        };

        log::info!("Total variants processed: {}", variant_count);
        log::info!("Done!");
        log::info!("Performance: {:.2} seconds, {:.2} variants/second", total_seconds, variants_per_second);

        // Print detailed instrumentation summary
        timing.print_summary();

        return Ok(());
    }

    // Handle VCF with --flash option (TheFlashVcfReaderParallel)
    if args.flash {
        // Create instrumentation timing collector for flash path
        let timing = Timing::new();
        timing.start(Phase::Initialization);

        if args.parallel_io {
            log::warn!("--parallel-io is no longer needed: --flash always reads in a background thread");
        }
        log::info!("Using TheFlashVcfReaderParallel for pipelined VCF parsing");

        // Construct output file paths
        let (output_tsv, output_vcf, output_sample, output_mendelian) = if let Some(ref region) = args.region {
            let sanitized_region = region.replace([':', '-'], "_");
            (
                args.output_dir.join(format!("summary.snv.{}.tsv", sanitized_region)),
                args.output_dir.join(format!("masked.{}.vcf.gz", sanitized_region)),
                args.output_dir.join(format!("summary.by-sample.{}.tsv", sanitized_region)),
                args.output_dir.join(format!("mendelian_errors.{}.tsv", sanitized_region))
            )
        } else {
            (
                args.output_dir.join("summary.snv.tsv"),
                args.output_dir.join("masked.vcf.gz"),
                args.output_dir.join("summary.by-sample.tsv"),
                args.output_dir.join("mendelian_errors.tsv")
            )
        };

        // Load config and get thresholds
        let config = load_config(args.config.as_ref())?;
        let thresholds = merge_config(&args, config);

        log::info!("Input VCF: {:?}", input_path);
        log::info!("Output directory: {:?}", args.output_dir);
        log::info!("QC Thresholds: min_dp={}, min_gq={}, high_dp={}",
            thresholds.min_dp, thresholds.min_gq, thresholds.high_dp);

        // Load sample list if provided
        let requested_samples: Option<HashSet<String>> = if let Some(ref sample_list_path) = args.sample_list {
            log::info!("Loading sample list from {:?}", sample_list_path);
            let samples = load_sample_list(sample_list_path)?;
            log::info!("Loaded {} sample names from file", samples.len());
            Some(samples)
        } else {
            None
        };

        // Open VCF file using TheFlashVcfReaderParallel
        let vcf_path_str = input_path.to_str().context("Invalid VCF path")?;
        let mut reader = TheFlashVcfReaderParallel::new(vcf_path_str)?;
        reader.set_parse_threads(args.parse_threads)?;

        // Load pedigree if FAM file is provided
        let mut pedigree: Option<Pedigree> = if let Some(ref fam_path) = args.fam_file {
            log::info!("Loading pedigree from FAM file: {:?}", fam_path);
            let sample_names = reader.samples();
            let ped = Pedigree::from_fam_file(fam_path, &sample_names)?;
            Some(ped)
        } else {
            None
        };

        log::info!("VCF file contains {} samples", reader.sample_count());
        log::info!("Output files:");
        log::info!("  - Variant summary: {:?}", output_tsv);
        log::info!("  - Sample summary: {:?}", output_sample);
        if args.fam_file.is_some() {
            log::info!("  - Mendelian errors: {:?}", output_mendelian);
        }
        if !args.no_output_vcf {
            if let Some(ref s3_uri) = args.output_s3 {
                log::info!("  - Masked VCF (S3): {}", s3_uri);
            } else {
                log::info!("  - Masked VCF: {:?}", output_vcf);
            }
        }

        timing.stop(Phase::Initialization);

        // Process using the unified reader
        let (variant_count, _sample_stats) = process_variants_unified(
            &mut reader,
            &output_tsv,
            &output_vcf,
            &output_sample,
            &output_mendelian,
            &thresholds,
            args.region.as_deref(),
            &requested_samples,
            &mut pedigree,
            args.chrx_mode(),
            &timing,
            args.compression_threads,
            &program_info,
            args.output_s3.as_deref(),
            args.no_output_vcf,
            &varoco_qc::VarocoOptions {
                vcf_path: args.vcf.clone(),
                qc_parquet: args.qc_parquet.clone(),
                sample_map: args.sample_map.clone(),
                unexplained_path: unexplained_tsv_path(&args.output_dir, args.region.as_deref()),
            },
        )?;

        // Calculate and display timing statistics
        let elapsed = start_time.elapsed();
        let total_seconds = elapsed.as_secs_f64();
        let variants_per_second = if total_seconds > 0.0 {
            variant_count as f64 / total_seconds
        } else {
            0.0
        };

        log::info!("Total variants processed: {}", variant_count);
        log::info!("Done!");
        log::info!("Performance: {:.2} seconds, {:.2} variants/second", total_seconds, variants_per_second);

        // Print detailed reader timing breakdown
        reader.print_timing_summary();

        // Print detailed instrumentation summary
        timing.print_summary();

        return Ok(());
    }

    // Construct output VCF filename based on input filename with "masked" prefix
    let input_stem = input_path
        .file_stem()
        .and_then(|s| s.to_str())
        .context("Failed to get input filename")?;

    // Remove .gz extension if present (for .vcf.gz files)
    let input_stem = if let Some(stripped) = input_stem.strip_suffix(".vcf") {
        stripped
    } else {
        input_stem
    };

    // Construct output file paths with region in filename if specified
    let (output_tsv, output_sample, output_vcf, output_mendelian) = if let Some(ref region) = args.region {
        // Sanitize region string for filename (replace : and - with _)
        let sanitized_region = region.replace([':', '-'], "_");
        (
            args.output_dir.join(format!("summary.snv.{}.tsv", sanitized_region)),
            args.output_dir.join(format!("summary.by-sample.{}.tsv", sanitized_region)),
            args.output_dir.join(format!("masked_{}.{}.vcf.gz", input_stem, sanitized_region)),
            args.output_dir.join(format!("mendelian_errors.{}.tsv", sanitized_region))
        )
    } else {
        (
            args.output_dir.join("summary.snv.tsv"),
            args.output_dir.join("summary.by-sample.tsv"),
            args.output_dir.join(format!("masked_{}.vcf.gz", input_stem)),
            args.output_dir.join("mendelian_errors.tsv")
        )
    };

    // Create compact output path if --make-compact is set
    let output_vcf_compact = if args.make_compact {
        if let Some(ref region) = args.region {
            let sanitized_region = region.replace([':', '-'], "_");
            Some(args.output_dir.join(format!("masked_{}.{}.compact.vcf.gz", input_stem, sanitized_region)))
        } else {
            Some(args.output_dir.join(format!("masked_{}.compact.vcf.gz", input_stem)))
        }
    } else {
        None
    };

    // Display version and commit info
    if let Some(ref commit) = git_commit {
        log::info!("Starting VCF QC analysis - {} v{} ({})", program_name, program_version, commit);
    } else {
        log::info!("Starting VCF QC analysis - {} v{}", program_name, program_version);
    }
    log::info!("Input file: {:?}", input_path);
    log::info!("Output directory: {:?}", args.output_dir);
    log::info!("Output files:");
    log::info!("  - Variant summary: {:?}", output_tsv);
    log::info!("  - Sample summary: {:?}", output_sample);
    if args.fam_file.is_some() {
        log::info!("  - Mendelian errors: {:?}", output_mendelian);
    }
    if !args.no_output_vcf {
        if let Some(ref s3_uri) = args.output_s3 {
            log::info!("  - Masked VCF (S3): {}", s3_uri);
        } else if args.make_compact {
            log::info!("  - Masked VCF (full - all FORMAT fields): {:?}", output_vcf);
            log::info!("  - Masked VCF (compact - GT only): {:?}", output_vcf_compact.as_ref().unwrap());
        } else {
            log::info!("  - Masked VCF: {:?}", output_vcf);
        }
    }

    // Check for compression tools if parallel compression is requested
    if args.compression_threads != 1 && !args.no_output_vcf {
        let tool = check_compression_tools();
        match tool {
            vcf_io::CompressionTool::IsalDoubleBuffer => {
                log::info!("Using ISA-L double buffer compression (high-performance native)");
            }
            vcf_io::CompressionTool::Bcftools => {
                log::info!("Detected bcftools - will use for parallel compression and indexing");
            }
            vcf_io::CompressionTool::Bgzip => {
                log::info!("Detected bgzip - will use for parallel compression (separate indexing)");
            }
            vcf_io::CompressionTool::None => {
                log::warn!("═══════════════════════════════════════════════════════════════");
                log::warn!("  WARNING: No parallel compression tools detected!");
                log::warn!("  Install bcftools (preferred) or htslib/samtools for 4-8x faster compression.");
                log::warn!("  Falling back to single-threaded compression.");
                log::warn!("═══════════════════════════════════════════════════════════════");
            }
        }
    }

    // Load and merge config
    let config = load_config(args.config.as_ref())?;
    let thresholds = merge_config(&args, config);

    log::info!("QC Thresholds:");
    log::info!("  Min DP: {}", thresholds.min_dp);
    log::info!("  Min GQ: {}", thresholds.min_gq);
    log::info!("  High DP: {}", thresholds.high_dp);
    log::info!("  CallRate threshold: {}", thresholds.callrate_threshold);
    log::info!("  Max missing rate: {}", thresholds.max_missing_rate);

    // Check for index file if region is specified
    if args.region.is_some() {
        check_index_exists(&input_path)?;
    }

    // Load sample list if provided (will match against VCF header later)
    let requested_samples: Option<HashSet<String>> = if let Some(ref sample_list_path) = args.sample_list {
        log::info!("Loading sample list from {:?}", sample_list_path);
        let samples = load_sample_list(sample_list_path)?;
        log::info!("Loaded {} sample names from file", samples.len());
        Some(samples)
    } else {
        None
    };

    // Create instrumentation timing collector
    let timing = Timing::new();

    // Time initialization phase
    timing.start(Phase::Initialization);

    // Process variants based on whether a region is specified
    let (variant_count, sample_stats_vec, pedigree) = if let Some(region_str) = &args.region {
        // Use IndexedReader for region-based queries
        log::info!("Processing variants in region: {}", region_str);

        // Open VCF file - use from_url() for remote URLs, from_path() for local files
        let mut indexed_reader = if is_remote_url(&input_path) {
            let vcf_str = input_path.to_str().context("Invalid VCF path")?;
            let url = Url::parse(vcf_str)
                .context(format!("Failed to parse URL: {}", vcf_str))?;
            bcf::IndexedReader::from_url(&url)
                .context("Failed to open VCF file from URL with index")?
        } else {
            bcf::IndexedReader::from_path(&input_path)
                .context("Failed to open VCF file with index")?
        };
        varoco_qc::reject_masked_htslib(indexed_reader.header())?;

        // Parse region string (format: chr:start-end)
        let (rid, start, end) = parse_region(region_str, indexed_reader.header())?;
        indexed_reader.fetch(rid, start, end)
            .context(format!("Failed to fetch region: {}", region_str))?;

        timing.stop(Phase::Initialization);

        // Process variants using the generic function
        process_variants(
            &mut indexed_reader,
            &output_tsv,
            &output_vcf,
            output_vcf_compact.as_ref(),
            &output_mendelian,
            &thresholds,
            &args,
            &program_info,
            &requested_samples,
            &timing,
        )?
    } else {
        // Use regular Reader for whole-file processing
        log::info!("Processing all variants...");

        // Open VCF file - use from_url() for remote URLs, from_path() for local files
        let mut reader = if is_remote_url(&input_path) {
            let vcf_str = input_path.to_str().context("Invalid VCF path")?;
            let url = Url::parse(vcf_str)
                .context(format!("Failed to parse URL: {}", vcf_str))?;
            bcf::Reader::from_url(&url)
                .context("Failed to open VCF file from URL")?
        } else {
            bcf::Reader::from_path(&input_path)
                .context("Failed to open VCF file")?
        };
        varoco_qc::reject_masked_htslib(reader.header())?;

        timing.stop(Phase::Initialization);

        // Process variants using the generic function
        process_variants(
            &mut reader,
            &output_tsv,
            &output_vcf,
            output_vcf_compact.as_ref(),
            &output_mendelian,
            &thresholds,
            &args,
            &program_info,
            &requested_samples,
            &timing,
        )?
    };

    log::info!("Total variants processed: {}", variant_count);
    log::info!("Variant summary written to {:?}", output_tsv);

    // Write sample summary output with timing
    {
        let _timer = timing.scoped(Phase::SampleSummary);
        log::info!("Writing sample summary to {:?}", output_sample);
        write_sample_summary(&sample_stats_vec, &output_sample, pedigree.as_ref())?;
    }

    // Calculate and display timing statistics
    let elapsed = start_time.elapsed();
    let total_seconds = elapsed.as_secs_f64();
    let variants_per_second = if total_seconds > 0.0 {
        variant_count as f64 / total_seconds
    } else {
        0.0
    };

    log::info!("Done!");
    log::info!("═══════════════════════════════════════════════════════════════");
    log::info!("Performance Summary:");
    log::info!("  Total time: {:.2} seconds", total_seconds);

    // Display in human-readable format if >= 60 seconds
    if total_seconds >= 60.0 {
        let total_secs = total_seconds as u64;
        let days = total_secs / 86400;
        let hours = (total_secs % 86400) / 3600;
        let minutes = (total_secs % 3600) / 60;
        let seconds = total_secs % 60;

        if days > 0 {
            log::info!("              {} days, {} hours, {} mins, {} secs", days, hours, minutes, seconds);
        } else if hours > 0 {
            log::info!("              {} hours, {} mins, {} secs", hours, minutes, seconds);
        } else {
            log::info!("              {} mins, {} secs", minutes, seconds);
        }
    }

    log::info!("  Throughput: {:.2} variants/second", variants_per_second);
    log::info!("═══════════════════════════════════════════════════════════════");

    // Print detailed instrumentation summary
    timing.print_summary();

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::NamedTempFile;
    use std::io::Write;

    #[test]
    fn test_is_remote_url_s3() {
        let path = Path::new("s3://bucket/file.vcf.gz");
        assert!(is_remote_url(path));
    }

    #[test]
    fn test_is_remote_url_https() {
        let path = Path::new("https://example.com/file.vcf.gz");
        assert!(is_remote_url(path));
    }

    #[test]
    fn test_is_remote_url_local() {
        let path = Path::new("/home/user/file.vcf.gz");
        assert!(!is_remote_url(path));
    }

    #[test]
    fn test_load_config_valid() {
        let mut temp_file = NamedTempFile::new().unwrap();
        writeln!(temp_file, "min_dp = 15").unwrap();
        writeln!(temp_file, "min_gq = 25").unwrap();
        writeln!(temp_file, "high_dp = 600").unwrap();
        writeln!(temp_file, "max_missing_rate = 0.3").unwrap();
        temp_file.flush().unwrap();

        let config = load_config(Some(&temp_file.path().to_path_buf())).unwrap();
        assert!(config.is_some());
        let config = config.unwrap();
        assert_eq!(config.min_dp, Some(15));
        assert_eq!(config.min_gq, Some(25));
        assert_eq!(config.high_dp, Some(600));
        assert_eq!(config.max_missing_rate, Some(0.3));
    }

    #[test]
    fn test_load_config_none() {
        let config = load_config(None).unwrap();
        assert!(config.is_none());
    }

    #[test]
    fn test_load_config_invalid_file() {
        let path = PathBuf::from("/nonexistent/config.toml");
        let result = load_config(Some(&path));
        assert!(result.is_err());
    }

    #[test]
    fn test_merge_config_use_defaults() {
        let args = Args {
            command: None,
            vcf: Some(PathBuf::from("test.vcf.gz")),
            sav: None,
            output_dir: PathBuf::from("."),
            no_output_vcf: false,
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            config: None,
            max_missing_rate: 0.2,
            region: None,
            compression_threads: 1,
            log: None,
            log_error: false,
            log_warn: false,
            log_info: false,
            log_debug: false,
            log_trace: false,
            sample_list: None,
            make_compact: false,
            fam_file: None,
            chrx: false,
            par_aware: false,
            flash: false,
            parallel_io: false,
            parse_threads: 1,
            qc_parquet: Vec::new(),
            sample_map: None,
            output_s3: None,
            verbose: false,
        };

        let thresholds = merge_config(&args, None);
        assert_eq!(thresholds.min_dp, 10);
        assert_eq!(thresholds.min_gq, 20);
        assert_eq!(thresholds.high_dp, 500);
        assert_eq!(thresholds.callrate_threshold, 0.8);
        assert_eq!(thresholds.max_missing_rate, 0.2);
    }

    #[test]
    fn test_merge_config_override_from_config() {
        let args = Args {
            command: None,
            vcf: Some(PathBuf::from("test.vcf.gz")),
            sav: None,
            output_dir: PathBuf::from("."),
            no_output_vcf: false,
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            config: None,
            max_missing_rate: 0.2,
            region: None,
            compression_threads: 1,
            log: None,
            log_error: false,
            log_warn: false,
            log_info: false,
            log_debug: false,
            log_trace: false,
            sample_list: None,
            make_compact: false,
            fam_file: None,
            chrx: false,
            par_aware: false,
            flash: false,
            parallel_io: false,
            parse_threads: 1,
            qc_parquet: Vec::new(),
            sample_map: None,
            output_s3: None,
            verbose: false,
        };

        let config = Config {
            min_dp: Some(15),
            min_gq: Some(25),
            high_dp: Some(600),
            max_missing_rate: Some(0.3),
        };

        let thresholds = merge_config(&args, Some(config));
        assert_eq!(thresholds.min_dp, 15);
        assert_eq!(thresholds.min_gq, 25);
        assert_eq!(thresholds.high_dp, 600);
        assert_eq!(thresholds.callrate_threshold, 0.7);
        assert_eq!(thresholds.max_missing_rate, 0.3);
    }

    #[test]
    fn test_merge_config_partial_override() {
        let args = Args {
            command: None,
            vcf: Some(PathBuf::from("test.vcf.gz")),
            sav: None,
            output_dir: PathBuf::from("."),
            no_output_vcf: false,
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            config: None,
            max_missing_rate: 0.2,
            region: None,
            compression_threads: 1,
            log: None,
            log_error: false,
            log_warn: false,
            log_info: false,
            log_debug: false,
            log_trace: false,
            sample_list: None,
            make_compact: false,
            fam_file: None,
            chrx: false,
            par_aware: false,
            flash: false,
            parallel_io: false,
            parse_threads: 1,
            qc_parquet: Vec::new(),
            sample_map: None,
            output_s3: None,
            verbose: false,
        };

        let config = Config {
            min_dp: Some(15),
            min_gq: None,
            high_dp: None,
            max_missing_rate: None,
        };

        let thresholds = merge_config(&args, Some(config));
        assert_eq!(thresholds.min_dp, 15);  // From config
        assert_eq!(thresholds.min_gq, 20);  // From args
        assert_eq!(thresholds.high_dp, 500);  // From args
        assert_eq!(thresholds.max_missing_rate, 0.2);  // From args
    }

    #[test]
    fn test_load_sample_list_valid() {
        let mut temp_file = NamedTempFile::new().unwrap();
        writeln!(temp_file, "Sample1").unwrap();
        writeln!(temp_file, "Sample2").unwrap();
        writeln!(temp_file, "Sample3").unwrap();
        temp_file.flush().unwrap();

        let samples = load_sample_list(&temp_file.path().to_path_buf()).unwrap();
        assert_eq!(samples.len(), 3);
        assert!(samples.contains("Sample1"));
        assert!(samples.contains("Sample2"));
        assert!(samples.contains("Sample3"));
    }

    #[test]
    fn test_load_sample_list_with_whitespace() {
        let mut temp_file = NamedTempFile::new().unwrap();
        writeln!(temp_file, "  Sample1  ").unwrap();
        writeln!(temp_file, "").unwrap();
        writeln!(temp_file, "Sample2").unwrap();
        temp_file.flush().unwrap();

        let samples = load_sample_list(&temp_file.path().to_path_buf()).unwrap();
        assert_eq!(samples.len(), 2);
        assert!(samples.contains("Sample1"));
        assert!(samples.contains("Sample2"));
    }

    #[test]
    fn test_load_sample_list_empty() {
        let temp_file = NamedTempFile::new().unwrap();
        let result = load_sample_list(&temp_file.path().to_path_buf());
        assert!(result.is_err());
    }

    #[test]
    fn test_validate_output_dir_nonexistent() {
        let temp_dir = tempfile::tempdir().unwrap();
        let new_dir = temp_dir.path().join("new_output_dir");

        // Directory doesn't exist yet
        assert!(!new_dir.exists());

        // Should create it
        let result = validate_output_dir(&new_dir);
        assert!(result.is_ok());
        assert!(new_dir.exists());
        assert!(new_dir.is_dir());
    }

    #[test]
    fn test_validate_output_dir_existing_dir() {
        let temp_dir = tempfile::tempdir().unwrap();
        let result = validate_output_dir(&temp_dir.path().to_path_buf());
        assert!(result.is_ok());
    }

    #[test]
    fn test_validate_output_dir_file_not_dir() {
        let temp_file = NamedTempFile::new().unwrap();
        let result = validate_output_dir(&temp_file.path().to_path_buf());
        assert!(result.is_err());
    }
}
