//! VCF input/output operations.
//!
//! This module handles VCF file I/O operations for the VCF QC tool:
//! - `StreamingVcfWriter`: Generate filtered VCF with masked genotypes and recalculated INFO fields (AN, AC, AF)
//! - `check_index_exists`: Verify that VCF index files (.tbi or .csi) exist for region queries
//! - `parse_region`: Parse region strings (chr:start-end) for indexed VCF queries
//! - `check_compression_tools`: Detect available compression tools (bcftools, bgzip)
//!
//! The VCF output includes bgzip compression and automatic tabix indexing for downstream analysis.

use anyhow::{Context, Result};
use rust_htslib::bcf;
use std::path::PathBuf;
use std::mem::ManuallyDrop;
use std::sync::{Arc, Mutex, OnceLock};
use std::sync::atomic::{AtomicU64, Ordering};
use crate::types::VariantRecord;
use crate::double_buffer_writer::{DoubleBufferVcfWriter, S3VcfWriter};
use crate::indexed_bgzf_writer::IndexedBgzfWriter;
use crate::s3_upload::S3Path;
use crate::variant_reader::{PassThroughData, UnifiedVariant};

/// Timing statistics for VCF formatting pipeline (in microseconds)
#[derive(Default)]
pub struct VcfFormattingStats {
    /// Time spent formatting VCF lines (converting variant data to text)
    pub format_time_us: AtomicU64,
    /// Time spent writing to buffer (write_bytes calls)
    pub write_time_us: AtomicU64,
    /// Total bytes formatted (VCF line sizes before compression)
    pub bytes_formatted: AtomicU64,
    /// Number of variants formatted
    pub variants_formatted: AtomicU64,
}

impl VcfFormattingStats {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn log_summary(&self) {
        let format_time = self.format_time_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let write_time = self.write_time_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let bytes = self.bytes_formatted.load(Ordering::Relaxed);
        let variants = self.variants_formatted.load(Ordering::Relaxed);
        let total = format_time + write_time;

        let format_throughput = if format_time > 0.0 {
            bytes as f64 / (1024.0 * 1024.0) / format_time
        } else {
            0.0
        };

        let avg_line_size = if variants > 0 {
            bytes as f64 / variants as f64
        } else {
            0.0
        };

        log::info!("VCF Formatting Timing Breakdown:");
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!(
            "  VCF line formatting       {:>7.2}s  ({:>5.1}%)  [{:.1} MB/s, {:.0} bytes/line avg]",
            format_time,
            if total > 0.0 { format_time / total * 100.0 } else { 0.0 },
            format_throughput,
            avg_line_size
        );
        log::info!(
            "  Buffer write (write_bytes){:>7.2}s  ({:>5.1}%)  [{} variants]",
            write_time,
            if total > 0.0 { write_time / total * 100.0 } else { 0.0 },
            variants
        );
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!(
            "  Total VCF output time     {:>7.2}s  [{:.1} MB formatted]",
            total,
            bytes as f64 / (1024.0 * 1024.0)
        );
        log::info!("────────────────────────────────────────────────────────────────");
    }
}

/// Global registry for active FIFO paths to enable cleanup on signal
static ACTIVE_FIFOS: OnceLock<Arc<Mutex<Vec<PathBuf>>>> = OnceLock::new();

/// Register a FIFO path for cleanup on signal
fn register_fifo(path: PathBuf) {
    let registry = ACTIVE_FIFOS.get_or_init(|| Arc::new(Mutex::new(Vec::new())));
    if let Ok(mut fifos) = registry.lock() {
        fifos.push(path);
    }
}

/// Unregister a FIFO path (called on normal cleanup)
fn unregister_fifo(path: &PathBuf) {
    if let Some(registry) = ACTIVE_FIFOS.get() {
        if let Ok(mut fifos) = registry.lock() {
            fifos.retain(|p| p != path);
        }
    }
}

/// Clean up all registered FIFOs (called on signal)
pub fn cleanup_all_fifos() {
    if let Some(registry) = ACTIVE_FIFOS.get() {
        if let Ok(mut fifos) = registry.lock() {
            for fifo in fifos.drain(..) {
                let _ = std::fs::remove_file(&fifo);
                log::debug!("Cleaned up FIFO: {:?}", fifo);
            }
        }
    }
}

pub fn check_index_exists(vcf_path: &PathBuf) -> Result<()> {
    let vcf_path_str = vcf_path.to_str().context("Invalid VCF path")?;

    // For S3 URLs, we can't check index existence directly
    // rust-htslib will automatically look for .tbi or .csi when opening
    // We just log a warning and let the library handle it
    if vcf_path_str.starts_with("s3://") || vcf_path_str.starts_with("gs://") || vcf_path_str.starts_with("http://") || vcf_path_str.starts_with("https://") {
        log::info!("Remote URL detected: {}. Index file (.tbi or .csi) must exist at the same location.", vcf_path_str);
        log::info!("Expected index location: {}.tbi or {}.csi", vcf_path_str, vcf_path_str);
        // For remote files, we'll let rust-htslib handle index detection
        // It will fail with a clear error if the index is missing
        return Ok(());
    }

    // For local files, check explicitly
    // Check for .tbi index (append .tbi to the full path)
    let mut tbi_path = vcf_path.clone();
    tbi_path.set_extension(format!("{}.tbi", vcf_path.extension().and_then(|s| s.to_str()).unwrap_or("vcf.gz")));

    // More robust: just append ".tbi" to the full filename
    let tbi_path = PathBuf::from(format!("{}.tbi", vcf_path.display()));
    if tbi_path.exists() {
        log::info!("Found tabix index: {:?}", tbi_path);
        return Ok(());
    }

    // Check for .csi index (append .csi to the full path)
    let csi_path = PathBuf::from(format!("{}.csi", vcf_path.display()));
    if csi_path.exists() {
        log::info!("Found CSI index: {:?}", csi_path);
        return Ok(());
    }

    // No index found
    Err(anyhow::anyhow!(
        "No index file found for {:?}. Region filtering requires an index (.tbi or .csi). \
         Create one with: tabix -p vcf {:?}",
        vcf_path,
        vcf_path
    ))
}

pub fn parse_region(region_str: &str, header: &bcf::header::HeaderView) -> Result<(u32, u64, Option<u64>)> {
    // Parse region string in format: chr:start-end
    let parts: Vec<&str> = region_str.split(':').collect();
    if parts.len() != 2 {
        return Err(anyhow::anyhow!(
            "Invalid region format: {}. Expected format: chr:start-end",
            region_str
        ));
    }

    let chr = parts[0];
    let coords = parts[1];

    // Get chromosome/contig ID
    let rid = header.name2rid(chr.as_bytes())
        .map_err(|_| anyhow::anyhow!("Chromosome '{}' not found in VCF header", chr))?;

    // Parse coordinates
    let coord_parts: Vec<&str> = coords.split('-').collect();
    if coord_parts.len() != 2 {
        return Err(anyhow::anyhow!(
            "Invalid coordinate format: {}. Expected format: start-end",
            coords
        ));
    }

    let start: u64 = coord_parts[0].parse()
        .context("Invalid start position")?;
    let end: u64 = coord_parts[1].parse()
        .context("Invalid end position")?;

    // VCF positions are 1-based, but rust-htslib expects 0-based
    Ok((rid, start - 1, Some(end)))
}

use std::process::{Command, Stdio, Child};

/// Compression tool available for parallel compression
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CompressionTool {
    IsalDoubleBuffer,  // New high-performance mode - ISA-L with double buffering
    Bcftools,          // Legacy - can compress and index simultaneously
    Bgzip,             // Fallback - compression only, need separate indexing
    None,              // No external tool - use single-threaded rust-htslib
}

/// Program metadata for VCF header annotation
pub struct ProgramInfo<'a> {
    pub name: &'a str,
    pub version: &'a str,
    pub git_commit: Option<&'a str>,
    pub args: &'a str,
}

/// Streaming VCF writer that processes records during the main iteration.
/// This is initialized before processing begins and accepts records one at a time.
/// Supports multiple compression backends:
/// - ISA-L double buffer (default): High-performance native compression
/// - ISA-L S3 mode: Compress to memory and upload directly to S3
/// - bcftools: External tool with parallel compression and indexing
/// - bgzip: External fallback with separate indexing
/// When --make-compact is enabled, uses tee to write both full and compact VCFs in parallel.
pub struct StreamingVcfWriter {
    /// rust-htslib Writer for bcftools/bgzip/none modes (None for ISA-L mode)
    writer: Option<bcf::Writer>,
    /// ISA-L double buffer writer (None for legacy modes or S3 mode)
    isal_writer: Option<DoubleBufferVcfWriter>,
    /// S3 VCF writer for direct S3 uploads (None for local file modes)
    s3_writer: Option<S3VcfWriter>,
    /// S3 output URI (e.g., s3://bucket/path/file.vcf.gz)
    s3_output_uri: Option<String>,
    /// Stored header for ISA-L mode (needed for formatting records)
    header_view: Option<bcf::header::HeaderView>,
    output_path: PathBuf,
    output_path_compact: Option<PathBuf>,  // Compact VCF path if --make-compact is set
    written_count: usize,
    genotype_buffer: Vec<bcf::record::GenotypeAllele>,
    compression_process: Option<Child>,  // Primary bcftools process (or bgzip)
    compression_process_compact: Option<Child>,  // Secondary bcftools for compact VCF
    tee_process: Option<Child>,  // tee process for duplicating stream
    compression_tool: CompressionTool,
    fifo_path: Option<PathBuf>,  // FIFO path if using external compression
    fifo_path_full: Option<PathBuf>,  // FIFO for full VCF (when using tee)
    fifo_path_compact: Option<PathBuf>,  // FIFO for compact VCF (when using tee)
    /// Timing statistics for VCF formatting (ISA-L and S3 modes)
    formatting_stats: Arc<VcfFormattingStats>,
}

impl Drop for StreamingVcfWriter {
    fn drop(&mut self) {
        // Ensure FIFOs are cleaned up if something goes wrong
        if let Some(ref fifo) = self.fifo_path {
            unregister_fifo(fifo);
            let _ = std::fs::remove_file(fifo);
        }
        if let Some(ref fifo) = self.fifo_path_full {
            unregister_fifo(fifo);
            let _ = std::fs::remove_file(fifo);
        }
        if let Some(ref fifo) = self.fifo_path_compact {
            unregister_fifo(fifo);
            let _ = std::fs::remove_file(fifo);
        }
    }
}

/// Check which compression tools are available in the system.
/// By default, uses ISA-L double buffer mode for best performance.
/// Falls back to bcftools/bgzip if ISAL_DISABLED env var is set.
pub fn check_compression_tools() -> CompressionTool {
    // Check if ISA-L should be disabled (for testing/debugging)
    if std::env::var("ISAL_DISABLED").is_ok() {
        log::info!("ISA-L disabled via ISAL_DISABLED environment variable");
    } else {
        // ISA-L is always available as a Rust crate - use it by default
        return CompressionTool::IsalDoubleBuffer;
    }

    // Fallback: Try bcftools (can compress and index)
    if Command::new("bcftools")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
    {
        return CompressionTool::Bcftools;
    }

    // Fallback: Try bgzip
    if Command::new("bgzip")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
    {
        return CompressionTool::Bgzip;
    }

    CompressionTool::None
}

/// Format a BCF header as VCF text.
/// This is needed for ISA-L mode which writes raw VCF text.
fn format_vcf_header(out_header: &bcf::Header, original_header: &bcf::header::HeaderView) -> Result<String> {
    // Create a temporary file to get the header text using rust-htslib
    // This is a workaround since we can't directly get header text
    use std::io::Read;

    let temp_dir = std::env::temp_dir();
    let temp_path = temp_dir.join(format!("vcf_header_{}.vcf", std::process::id()));

    // Write a minimal VCF with just the header
    {
        let writer = bcf::Writer::from_path(
            &temp_path,
            out_header,
            true,  // uncompressed
            bcf::Format::Vcf,
        ).context("Failed to create temp VCF for header extraction")?;
        // Writer drops here, flushing header to file
        drop(writer);
    }

    // Read the header back
    let mut file = std::fs::File::open(&temp_path)
        .context("Failed to open temp VCF")?;
    let mut result = String::new();
    file.read_to_string(&mut result)?;

    // Clean up temp file
    let _ = std::fs::remove_file(&temp_path);

    // The file contains just the header (no records)
    // Make sure the sample line is included
    if !result.contains("#CHROM") {
        // Build the #CHROM header line
        let mut chrom_line = String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");

        // Add sample names
        for sample in original_header.samples() {
            chrom_line.push('\t');
            chrom_line.push_str(&String::from_utf8_lossy(sample));
        }
        chrom_line.push('\n');

        result.push_str(&chrom_line);
    }

    // Ensure it ends with a newline
    if !result.ends_with('\n') {
        result.push('\n');
    }

    Ok(result)
}

/// Format a BCF record as a VCF text line.
/// This is needed for ISA-L mode which writes raw VCF text.
fn format_vcf_record(
    record: &bcf::Record,
    header: &bcf::header::HeaderView,
    variant_record: &VariantRecord,
    masked_genotypes: &[bool],
) -> Result<String> {
    use std::fmt::Write;

    let mut line = String::with_capacity(8192); // Pre-allocate reasonable size

    // CHROM
    let rid = record.rid().context("No chromosome ID")?;
    let chrom = std::str::from_utf8(header.rid2name(rid)?)?;
    line.push_str(chrom);
    line.push('\t');

    // POS (1-based in VCF)
    write!(line, "{}\t", record.pos() + 1)?;

    // ID
    let id = record.id();
    if id.is_empty() || id == b"." {
        line.push('.');
    } else {
        line.push_str(std::str::from_utf8(&id)?);
    }
    line.push('\t');

    // REF and ALT
    let alleles = record.alleles();
    if !alleles.is_empty() {
        line.push_str(std::str::from_utf8(alleles[0])?);
    } else {
        line.push('.');
    }
    line.push('\t');

    if alleles.len() > 1 {
        for (i, alt) in alleles.iter().skip(1).enumerate() {
            if i > 0 {
                line.push(',');
            }
            line.push_str(std::str::from_utf8(alt)?);
        }
    } else {
        line.push('.');
    }
    line.push('\t');

    // QUAL
    let qual = record.qual();
    if qual.is_nan() || qual < 0.0 {
        line.push('.');
    } else {
        write!(line, "{:.2}", qual)?;
    }
    line.push('\t');

    // FILTER
    let filters: Vec<_> = record.filters().collect();
    if filters.is_empty() {
        line.push('.');
    } else {
        let mut first = true;
        for filter_id in filters {
            if !first {
                line.push(';');
            }
            first = false;
            let filter_bytes = header.id_to_name(bcf::header::Id(filter_id.0));
            let filter_name = String::from_utf8_lossy(&filter_bytes);
            line.push_str(&filter_name);
        }
    }
    line.push('\t');

    // INFO - write recalculated AN, AC, AF
    write!(line, "AN={}", variant_record.an)?;
    write!(line, ";AC={}", variant_record.ac.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(","))?;
    write!(line, ";AF={}", variant_record.af.iter().map(|v| format!("{:.6}", v)).collect::<Vec<_>>().join(","))?;
    line.push('\t');

    // FORMAT - we write GT:DP:GQ for all samples
    line.push_str("GT:DP:GQ");
    line.push('\t');

    // Get genotype and format field data
    let genotypes = record.genotypes()?;
    let dp_values: Vec<i32> = record.format(b"DP")
        .integer()
        .map(|v| v.iter().map(|x| x.first().copied().unwrap_or(-1)).collect())
        .unwrap_or_else(|_| vec![-1; header.sample_count() as usize]);
    let gq_values: Vec<i32> = record.format(b"GQ")
        .integer()
        .map(|v| v.iter().map(|x| x.first().copied().unwrap_or(-1)).collect())
        .unwrap_or_else(|_| vec![-1; header.sample_count() as usize]);

    // Write sample data
    for (sample_idx, &is_masked) in masked_genotypes.iter().enumerate() {
        if sample_idx > 0 {
            line.push('\t');
        }

        // Genotype
        if is_masked {
            line.push_str("./.");
        } else {
            let gt = genotypes.get(sample_idx);
            if gt.is_empty() {
                line.push_str("./.");
            } else {
                // Format genotype
                for (i, allele) in gt.iter().enumerate() {
                    if i > 0 {
                        // Check if phased
                        match allele {
                            bcf::record::GenotypeAllele::Phased(a) => {
                                line.push('|');
                                write!(line, "{}", a)?;
                            }
                            bcf::record::GenotypeAllele::Unphased(a) => {
                                line.push('/');
                                write!(line, "{}", a)?;
                            }
                            bcf::record::GenotypeAllele::UnphasedMissing => {
                                line.push_str("/.");
                            }
                            bcf::record::GenotypeAllele::PhasedMissing => {
                                line.push_str("|.");
                            }
                        }
                    } else {
                        match allele {
                            bcf::record::GenotypeAllele::Phased(a) |
                            bcf::record::GenotypeAllele::Unphased(a) => {
                                write!(line, "{}", a)?;
                            }
                            bcf::record::GenotypeAllele::UnphasedMissing |
                            bcf::record::GenotypeAllele::PhasedMissing => {
                                line.push('.');
                            }
                        }
                    }
                }
            }
        }

        // DP
        line.push(':');
        let dp = dp_values.get(sample_idx).copied().unwrap_or(-1);
        if dp < 0 {
            line.push('.');
        } else {
            write!(line, "{}", dp)?;
        }

        // GQ
        line.push(':');
        let gq = gq_values.get(sample_idx).copied().unwrap_or(-1);
        if gq < 0 {
            line.push('.');
        } else {
            write!(line, "{}", gq)?;
        }
    }

    line.push('\n');
    Ok(line)
}

/// Format a UnifiedVariant as a VCF text line.
/// This is used for ISA-L/S3 mode with Flash and SAV readers.
pub fn format_unified_variant_to_vcf(
    variant: &UnifiedVariant,
    variant_record: &VariantRecord,
    masked_genotypes: &[bool],
) -> String {
    use std::fmt::Write;

    let mut line = String::with_capacity(8192);

    // CHROM
    line.push_str(&variant.chrom);
    line.push('\t');

    // POS (already 1-based in UnifiedVariant)
    write!(line, "{}\t", variant.pos).unwrap();

    // ID
    if variant.id.is_empty() || variant.id == "." {
        line.push('.');
    } else {
        line.push_str(&variant.id);
    }
    line.push('\t');

    // REF
    line.push_str(&variant.ref_allele);
    line.push('\t');

    // ALT
    if variant.alt_alleles.is_empty() {
        line.push('.');
    } else {
        for (i, alt) in variant.alt_alleles.iter().enumerate() {
            if i > 0 {
                line.push(',');
            }
            line.push_str(alt);
        }
    }
    line.push('\t');

    // QUAL
    if variant.qual.is_nan() || variant.qual < 0.0 {
        line.push('.');
    } else {
        write!(line, "{:.2}", variant.qual).unwrap();
    }
    line.push('\t');

    // FILTER
    if variant.filters.is_empty() {
        line.push('.');
    } else {
        for (i, filter) in variant.filters.iter().enumerate() {
            if i > 0 {
                line.push(';');
            }
            line.push_str(filter);
        }
    }
    line.push('\t');

    // INFO - write recalculated AN, AC, AF
    write!(line, "AN={}", variant_record.an).unwrap();
    write!(line, ";AC={}", variant_record.ac.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(",")).unwrap();
    write!(line, ";AF={}", variant_record.af.iter().map(|v| format!("{:.6}", v)).collect::<Vec<_>>().join(",")).unwrap();
    line.push('\t');

    // FORMAT - GT:DP:GQ
    line.push_str("GT:DP:GQ");

    // Sample data
    let (ploidy, ref gt_data) = &variant.gt;
    let sample_count = masked_genotypes.len();

    for sample_idx in 0..sample_count {
        line.push('\t');

        // Genotype
        if masked_genotypes[sample_idx] {
            // Masked genotype
            if *ploidy == 1 {
                line.push('.');
            } else {
                line.push_str("./.");
            }
        } else {
            // Original genotype
            let gt_start = sample_idx * ploidy;
            for p in 0..*ploidy {
                if p > 0 {
                    line.push('/'); // Unphased separator
                }
                let allele = gt_data.get(gt_start + p).copied().unwrap_or(-1);
                if allele < 0 {
                    line.push('.');
                } else {
                    write!(line, "{}", allele).unwrap();
                }
            }
        }

        // DP
        line.push(':');
        let dp = variant.dp.get(sample_idx).copied().unwrap_or(-1);
        if dp < 0 {
            line.push('.');
        } else {
            write!(line, "{}", dp).unwrap();
        }

        // GQ
        line.push(':');
        let gq = variant.gq.get(sample_idx).copied().unwrap_or(-1);
        if gq < 0 {
            line.push('.');
        } else {
            write!(line, "{}", gq).unwrap();
        }
    }

    line.push('\n');
    line
}

/// Format a UnifiedVariant using pass-through mode for samples.
/// This is much faster than format_unified_variant_to_vcf because it copies
/// raw sample bytes directly instead of re-formatting each field.
///
/// For masked samples, we replace only the GT field with "./." and copy the rest.
/// For unmasked samples, we copy the entire raw sample data directly.
pub fn format_passthrough_variant_to_vcf(
    variant: &UnifiedVariant,
    variant_record: &VariantRecord,
    masked_genotypes: &[bool],
    passthrough: &PassThroughData,
) -> Vec<u8> {
    use std::io::Write;

    // Estimate output size: fixed fields (~100) + INFO (~50) + FORMAT (~30) + samples (~50 * n)
    let sample_count = masked_genotypes.len();
    let estimated_size = 200 + passthrough.raw_samples.len();
    let mut output = Vec::with_capacity(estimated_size);

    // CHROM
    output.extend_from_slice(variant.chrom.as_bytes());
    output.push(b'\t');

    // POS (already 1-based)
    let mut itoa_buf = itoa::Buffer::new();
    output.extend_from_slice(itoa_buf.format(variant.pos).as_bytes());
    output.push(b'\t');

    // ID
    if variant.id.is_empty() || variant.id == "." {
        output.push(b'.');
    } else {
        output.extend_from_slice(variant.id.as_bytes());
    }
    output.push(b'\t');

    // REF
    output.extend_from_slice(variant.ref_allele.as_bytes());
    output.push(b'\t');

    // ALT
    if variant.alt_alleles.is_empty() {
        output.push(b'.');
    } else {
        for (i, alt) in variant.alt_alleles.iter().enumerate() {
            if i > 0 {
                output.push(b',');
            }
            output.extend_from_slice(alt.as_bytes());
        }
    }
    output.push(b'\t');

    // QUAL
    if variant.qual.is_nan() || variant.qual < 0.0 {
        output.push(b'.');
    } else {
        // Use write! for float formatting (not hot path, only 1 per variant)
        write!(output, "{:.2}", variant.qual).unwrap();
    }
    output.push(b'\t');

    // FILTER
    if variant.filters.is_empty() {
        output.push(b'.');
    } else {
        for (i, filter) in variant.filters.iter().enumerate() {
            if i > 0 {
                output.push(b';');
            }
            output.extend_from_slice(filter.as_bytes());
        }
    }
    output.push(b'\t');

    // INFO - recalculated AN, AC, AF
    output.extend_from_slice(b"AN=");
    output.extend_from_slice(itoa_buf.format(variant_record.an).as_bytes());
    output.extend_from_slice(b";AC=");
    for (i, &ac) in variant_record.ac.iter().enumerate() {
        if i > 0 {
            output.push(b',');
        }
        output.extend_from_slice(itoa_buf.format(ac).as_bytes());
    }
    output.extend_from_slice(b";AF=");
    for (i, &af) in variant_record.af.iter().enumerate() {
        if i > 0 {
            output.push(b',');
        }
        write!(output, "{:.6}", af).unwrap();
    }
    output.push(b'\t');

    // FORMAT - use original FORMAT string (preserves all fields like AD, SB, PL, RNC)
    output.extend_from_slice(&passthrough.format);

    // Sample data - this is where pass-through shines
    let offsets = &passthrough.sample_offsets;
    let raw = &passthrough.raw_samples;
    let (ploidy, _) = &variant.gt;

    for sample_idx in 0..sample_count {
        output.push(b'\t');

        // Get sample bounds from offsets
        let start = offsets[sample_idx] as usize;
        let end = if sample_idx < sample_count - 1 {
            // Not last sample: end is start of next sample - 1 (exclude tab)
            (offsets[sample_idx + 1] as usize).saturating_sub(1)
        } else {
            // Last sample: end is end of raw_samples
            offsets[sample_count] as usize
        };

        let sample_bytes = &raw[start..end];

        if masked_genotypes[sample_idx] {
            // Masked sample: replace GT with ./. and copy rest
            // GT is always first field, find the colon that ends it
            let gt_end = sample_bytes.iter().position(|&b| b == b':').unwrap_or(sample_bytes.len());

            // Write masked genotype
            if *ploidy == 1 {
                output.push(b'.');
            } else {
                output.extend_from_slice(b"./.");
            }

            // Copy everything after GT (including the colon and remaining fields)
            if gt_end < sample_bytes.len() {
                output.extend_from_slice(&sample_bytes[gt_end..]);
            }
        } else {
            // Unmasked sample: direct copy (the fast path!)
            output.extend_from_slice(sample_bytes);
        }
    }

    output.push(b'\n');
    output
}

/// Build a VCF header for unified variant output.
/// This creates a minimal valid VCF header with the required fields.
pub fn build_unified_vcf_header(
    sample_names: &[String],
    program_info: &ProgramInfo,
) -> String {
    let mut header = String::with_capacity(4096);

    // File format
    header.push_str("##fileformat=VCFv4.2\n");

    // Program info
    let commit_info = if let Some(commit) = program_info.git_commit {
        format!(",commit={}", commit)
    } else {
        String::new()
    };
    header.push_str(&format!(
        "##{}=<Version=\"{}\"{}>\n",
        program_info.name, program_info.version, commit_info
    ));
    header.push_str(&format!(
        "##{}_CommandLine=\"{}\"\n",
        program_info.name, program_info.args
    ));

    // INFO fields (recalculated by QC)
    header.push_str("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes (after QC filtering)\">\n");
    header.push_str("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes (after QC filtering), for each ALT allele, in the same order as listed\">\n");
    header.push_str("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency (after QC filtering), for each ALT allele, in the same order as listed\">\n");

    // FORMAT fields - include all common fields for pass-through compatibility
    header.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    header.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n");
    header.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n");
    header.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles\">\n");
    header.push_str("##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics for strand bias\">\n");
    header.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes\">\n");
    header.push_str("##FORMAT=<ID=RNC,Number=G,Type=String,Description=\"Reason for No Call\">\n");

    // Column header line
    header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for sample in sample_names {
        header.push('\t');
        header.push_str(sample);
    }
    header.push('\n');

    header
}

/// Build a VCF header for unified variant output while preserving input header metadata.
/// Combines original header lines with program metadata and updated INFO fields.
pub fn build_unified_vcf_header_with_input(
    input_header_lines: &[Vec<u8>],
    sample_names: &[String],
    program_info: &ProgramInfo,
) -> String {
    let mut header = String::with_capacity(8192);

    // File format (always first)
    header.push_str("##fileformat=VCFv4.2\n");

    // Program info
    let commit_info = if let Some(commit) = program_info.git_commit {
        format!(",commit={}", commit)
    } else {
        String::new()
    };
    header.push_str(&format!(
        "##{}=<Version=\"{}\"{}>\n",
        program_info.name, program_info.version, commit_info
    ));
    header.push_str(&format!(
        "##{}_CommandLine=\"{}\"\n",
        program_info.name, program_info.args
    ));

    // Add original header lines (except AN, AC, AF, fileformat, and #CHROM which we'll rebuild)
    for line in input_header_lines {
        let line_str = String::from_utf8_lossy(line);
        if line_str.starts_with("##fileformat=") {
            continue; // Skip, we already added our fileformat line
        }
        if line_str.starts_with("##INFO=<ID=AN,") {
            continue; // Skip, we'll add updated version
        }
        if line_str.starts_with("##INFO=<ID=AC,") {
            continue; // Skip, we'll add updated version
        }
        if line_str.starts_with("##INFO=<ID=AF,") {
            continue; // Skip, we'll add updated version
        }
        if line_str.starts_with("#CHROM\t") {
            continue; // Skip, we'll add our own #CHROM line with the correct sample names
        }
        // Add all other header lines as-is
        header.push_str(&line_str);
        if !line_str.ends_with('\n') {
            header.push('\n');
        }
    }

    // Add updated AN, AC, AF INFO fields (always include, replacing originals if present)
    header.push_str("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes (after QC filtering)\">\n");
    header.push_str("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes (after QC filtering), for each ALT allele, in the same order as listed\">\n");
    header.push_str("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency (after QC filtering), for each ALT allele, in the same order as listed\">\n");

    // Ensure FORMAT fields exist (add if missing)
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=GT,")
    }) {
        header.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=DP,")
    }) {
        header.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=GQ,")
    }) {
        header.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=AD,")
    }) {
        header.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=SB,")
    }) {
        header.push_str("##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics for strand bias\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=PL,")
    }) {
        header.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes\">\n");
    }
    if !input_header_lines.iter().any(|line| {
        String::from_utf8_lossy(line).starts_with("##FORMAT=<ID=RNC,")
    }) {
        header.push_str("##FORMAT=<ID=RNC,Number=G,Type=String,Description=\"Reason for No Call\">\n");
    }

    // Column header line
    header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for sample in sample_names {
        header.push('\t');
        header.push_str(sample);
    }
    header.push('\n');

    header
}

/// Writer mode for UnifiedVcfWriter
enum UnifiedWriterMode {
    /// Indexed local file output with single-pass index building
    IndexedLocal(IndexedBgzfWriter),
    /// S3 streaming upload
    S3Streaming(S3VcfWriter),
}

/// Streaming VCF writer for unified variants (Flash/SAV readers).
/// For local files: uses IndexedBgzfWriter for single-pass indexed output.
/// For S3: uses S3VcfWriter for streaming multipart upload.
pub struct UnifiedVcfWriter {
    writer: UnifiedWriterMode,
    output_path: PathBuf,
    written_count: usize,
    /// Timing statistics for VCF formatting
    formatting_stats: Arc<VcfFormattingStats>,
}

impl UnifiedVcfWriter {
    /// Create a new unified VCF writer.
    pub fn new(
        output_path: &PathBuf,
        sample_names: &[String],
        compression_threads: usize,
        program_info: &ProgramInfo,
        s3_output: Option<&str>,
        header_lines: Option<&[Vec<u8>]>,
    ) -> Result<Self> {
        // Build header, preserving input header if provided
        let header_text = if let Some(input_lines) = header_lines {
            build_unified_vcf_header_with_input(input_lines, sample_names, program_info)
        } else {
            build_unified_vcf_header(sample_names, program_info)
        };

        // Create appropriate writer based on output destination
        let writer = if let Some(s3_uri) = s3_output {
            let _ = S3Path::parse(s3_uri)
                .context(format!("Invalid S3 URI: {}", s3_uri))?;
            log::info!("Initializing indexed streaming S3 VCF writer for {}", s3_uri);
            // Use indexed streaming S3 mode for concurrent index building
            let mut s3_writer = S3VcfWriter::new_streaming_s3_indexed(s3_uri, compression_threads)?;
            s3_writer.write_header(&header_text)?;
            UnifiedWriterMode::S3Streaming(s3_writer)
        } else {
            log::info!("Initializing indexed VCF writer for {:?}", output_path);
            // Use indexed BGZF writer for single-pass index building
            let mut indexed_writer = IndexedBgzfWriter::new(output_path, compression_threads)?;
            indexed_writer.write_header(&header_text)?;
            UnifiedWriterMode::IndexedLocal(indexed_writer)
        };

        Ok(Self {
            writer,
            output_path: output_path.clone(),
            written_count: 0,
            formatting_stats: VcfFormattingStats::new(),
        })
    }

    /// Write a unified variant to the output.
    /// Uses pass-through mode if available (much faster for large sample counts).
    pub fn write_variant(
        &mut self,
        variant: &UnifiedVariant,
        variant_record: &VariantRecord,
        masked_genotypes: &[bool],
    ) -> Result<()> {
        // Time VCF line formatting
        let format_start = std::time::Instant::now();

        // Use pass-through mode if available (preserves all FORMAT fields, much faster)
        let vcf_line: Vec<u8> = if let Some(ref passthrough) = variant.passthrough {
            format_passthrough_variant_to_vcf(variant, variant_record, masked_genotypes, passthrough)
        } else {
            // Fall back to full formatting (only GT:DP:GQ)
            format_unified_variant_to_vcf(variant, variant_record, masked_genotypes).into_bytes()
        };
        let format_elapsed = format_start.elapsed();

        // Time buffer write
        let write_start = std::time::Instant::now();
        match &mut self.writer {
            UnifiedWriterMode::IndexedLocal(w) => {
                // Write with indexing metadata
                w.write_record(&variant.chrom, variant.pos as u64, &vcf_line)?;
            }
            UnifiedWriterMode::S3Streaming(w) => {
                // Write with indexing metadata (concurrent index building)
                w.write_record(&variant.chrom, variant.pos as u64, &vcf_line)?;
            }
        }
        let write_elapsed = write_start.elapsed();

        // Update timing stats
        self.formatting_stats.format_time_us.fetch_add(
            format_elapsed.as_micros() as u64,
            Ordering::Relaxed,
        );
        self.formatting_stats.write_time_us.fetch_add(
            write_elapsed.as_micros() as u64,
            Ordering::Relaxed,
        );
        self.formatting_stats.bytes_formatted.fetch_add(
            vcf_line.len() as u64,
            Ordering::Relaxed,
        );
        self.formatting_stats.variants_formatted.fetch_add(1, Ordering::Relaxed);

        self.written_count += 1;

        if self.written_count % 10000 == 0 {
            let mode = match &self.writer {
                UnifiedWriterMode::S3Streaming(_) => "S3 upload",
                UnifiedWriterMode::IndexedLocal(_) => "indexed VCF output",
            };
            log::info!("Streaming {} variants for {}", self.written_count, mode);
        }
        Ok(())
    }

    /// Finalize the output - compress and write to S3 or local file.
    pub fn finalize(self) -> Result<()> {
        log::info!("Finalizing unified VCF output ({} variants)", self.written_count);

        // Log VCF formatting timing breakdown
        self.formatting_stats.log_summary();

        match self.writer {
            UnifiedWriterMode::S3Streaming(mut writer) => {
                // Streaming S3 upload - data is being uploaded as it's compressed
                // Just need to finalize and wait for completion
                log::info!("Finalizing streaming S3 upload...");

                let bytes_uploaded = writer.finalize_streaming_s3()?;

                log::info!(
                    "Streaming S3 upload complete: {} bytes uploaded",
                    bytes_uploaded
                );

                log::info!("Unified VCF output complete (streaming S3 upload)");
            }
            UnifiedWriterMode::IndexedLocal(writer) => {
                // Finalize indexed writer - this writes the VCF and builds the tabix index
                // in a single pass (no second pass needed!)
                writer.finalize()?;

                log::info!("Unified VCF output complete with single-pass index");
            }
        }

        Ok(())
    }

    /// Get the count of written variants.
    pub fn written_count(&self) -> usize {
        self.written_count
    }
}

impl StreamingVcfWriter {
    /// Create a new streaming VCF writer with the given header.
    /// If compression_threads > 1, attempts to use external bcftools/bgzip for parallel compression.
    /// Falls back to single-threaded rust-htslib compression if no external tools are available.
    /// If make_compact is true, uses tee to write both full and compact VCFs in parallel.
    /// If s3_output is Some, writes directly to S3 instead of local file.
    pub fn new(
        output_vcf: &PathBuf,
        output_vcf_compact: Option<&PathBuf>,
        header: &bcf::header::HeaderView,
        compression_threads: usize,
        program_info: &ProgramInfo,
        make_compact: bool,
    ) -> Result<Self> {
        Self::new_with_s3(output_vcf, output_vcf_compact, header, compression_threads, program_info, make_compact, None)
    }

    /// Create a new streaming VCF writer with optional S3 output.
    /// If s3_output is Some, writes directly to S3 instead of local file.
    pub fn new_with_s3(
        output_vcf: &PathBuf,
        output_vcf_compact: Option<&PathBuf>,
        header: &bcf::header::HeaderView,
        compression_threads: usize,
        program_info: &ProgramInfo,
        make_compact: bool,
        s3_output: Option<&str>,
    ) -> Result<Self> {
        // Check for S3 output mode
        if let Some(s3_uri) = s3_output {
            log::info!("Initializing S3 VCF writer for {}", s3_uri);

            // Validate S3 URI
            let _ = S3Path::parse(s3_uri)
                .context(format!("Invalid S3 URI: {}", s3_uri))?;

            // Determine actual thread count
            let threads = if compression_threads == 0 {
                num_cpus::get()
            } else {
                compression_threads
            };

            log::info!("Using ISA-L S3 mode with {} compression threads", threads);
            if make_compact {
                log::warn!("═══════════════════════════════════════════════════════════════");
                log::warn!("  WARNING: --make-compact not supported with S3 output!");
                log::warn!("  Only full VCF will be uploaded to S3.");
                log::warn!("═══════════════════════════════════════════════════════════════");
            }

            // Build header from input
            let mut out_header = bcf::Header::from_template(header);

            // Add program information
            let commit_info = if let Some(commit) = program_info.git_commit {
                format!(",commit={}", commit)
            } else {
                String::new()
            };
            let version_line = format!(
                "##{}=<Version=\"{}\"{}>",
                program_info.name, program_info.version, commit_info
            );
            out_header.push_record(version_line.as_bytes());
            let cmdline = format!(
                "##{}_CommandLine=\"{}\"",
                program_info.name, program_info.args
            );
            out_header.push_record(cmdline.as_bytes());

            // Update INFO fields
            out_header.remove_info(b"AN");
            out_header.remove_info(b"AC");
            out_header.remove_info(b"AF");
            out_header.push_record(
                br#"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes (after QC filtering)">"#,
            );
            out_header.push_record(
                br#"##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes (after QC filtering), for each ALT allele, in the same order as listed">"#,
            );
            out_header.push_record(
                br#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency (after QC filtering), for each ALT allele, in the same order as listed">"#,
            );

            // Generate header text
            let header_text = format_vcf_header(&out_header, header)?;

            // Create streaming S3 writer for true streaming multipart upload
            let mut s3_writer = S3VcfWriter::new_streaming_s3(s3_uri, threads)?;
            s3_writer.write_header(&header_text)?;

            // Pre-allocate genotype buffer
            let genotype_buffer = Vec::with_capacity((header.sample_count() as usize) * 2);

            // Clone header for later use
            let header_clone = header.clone();

            return Ok(Self {
                writer: None,
                isal_writer: None,
                s3_writer: Some(s3_writer),
                s3_output_uri: Some(s3_uri.to_string()),
                header_view: Some(header_clone),
                output_path: output_vcf.clone(),
                output_path_compact: output_vcf_compact.cloned(),
                written_count: 0,
                genotype_buffer,
                compression_process: None,
                compression_process_compact: None,
                tee_process: None,
                compression_tool: CompressionTool::IsalDoubleBuffer,
                fifo_path: None,
                fifo_path_full: None,
                fifo_path_compact: None,
                formatting_stats: VcfFormattingStats::new(),
            });
        }

        // Local file output mode
        log::info!("Initializing streaming VCF writer for {:?}", output_vcf);
        if make_compact {
            if let Some(compact_path) = output_vcf_compact {
                log::info!("Parallel compact output enabled: {:?}", compact_path);
                log::info!("Compact VCF will contain only GT FORMAT field");
            }
        }

        // Determine actual thread count
        let threads = if compression_threads == 0 {
            num_cpus::get()
        } else {
            compression_threads
        };

        // Check for available compression tools if parallel compression is requested
        let compression_tool = if threads > 1 {
            check_compression_tools()
        } else {
            CompressionTool::None
        };

        match compression_tool {
            CompressionTool::IsalDoubleBuffer => {
                log::info!("Using ISA-L double buffer compression with {} threads", threads);
                if make_compact {
                    log::warn!("═══════════════════════════════════════════════════════════════");
                    log::warn!("  WARNING: --make-compact not yet supported with ISA-L mode!");
                    log::warn!("  Only full VCF will be generated.");
                    log::warn!("  Set ISAL_DISABLED=1 to use bcftools for compact VCF support.");
                    log::warn!("═══════════════════════════════════════════════════════════════");
                }
            }
            CompressionTool::Bcftools => {
                log::info!("Using bcftools for parallel compression and indexing with {} threads", threads);
            }
            CompressionTool::Bgzip => {
                log::info!("Using bgzip for parallel compression with {} threads (will index separately)", threads);
                if make_compact {
                    log::warn!("═══════════════════════════════════════════════════════════════");
                    log::warn!("  WARNING: --make-compact requires bcftools!");
                    log::warn!("  bgzip detected, but it cannot filter FORMAT fields.");
                    log::warn!("  Install bcftools to enable compact VCF generation.");
                    log::warn!("  Only full VCF will be generated.");
                    log::warn!("═══════════════════════════════════════════════════════════════");
                }
            }
            CompressionTool::None => {
                if threads > 1 {
                    log::warn!("Parallel compression requested but no external tools found");
                    log::warn!("Install bcftools (preferred) or htslib/samtools for parallel compression");
                    log::warn!("Falling back to single-threaded compression");
                }
                if make_compact {
                    log::warn!("═══════════════════════════════════════════════════════════════");
                    log::warn!("  WARNING: --make-compact requires bcftools!");
                    log::warn!("  No compression tools detected.");
                    log::warn!("  Install bcftools to enable compact VCF generation.");
                    log::warn!("  Only full VCF will be generated.");
                    log::warn!("═══════════════════════════════════════════════════════════════");
                }
                log::info!("Using single-threaded compression (rust-htslib)");
            }
        }

        // Create output header from input
        let mut out_header = bcf::Header::from_template(header);

        // Note: FORMAT field removal is handled by bcftools annotate when using external compression
        // For single-threaded mode, we keep the FORMAT fields in the output

        // Add program information to header
        let commit_info = if let Some(commit) = program_info.git_commit {
            format!(",commit={}", commit)
        } else {
            String::new()
        };

        // Add program version and commit line
        let version_line = format!(
            "##{}=<Version=\"{}\"{}>",
            program_info.name,
            program_info.version,
            commit_info
        );
        out_header.push_record(version_line.as_bytes());

        // Add command line on separate line
        let cmdline = format!(
            "##{}_CommandLine=\"{}\"",
            program_info.name,
            program_info.args
        );
        out_header.push_record(cmdline.as_bytes());

        // Update or add INFO fields for AN, AC, AF
        out_header.remove_info(b"AN");
        out_header.remove_info(b"AC");
        out_header.remove_info(b"AF");

        out_header.push_record(
            br#"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes (after QC filtering)">"#,
        );
        out_header.push_record(
            br#"##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes (after QC filtering), for each ALT allele, in the same order as listed">"#,
        );
        out_header.push_record(
            br#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency (after QC filtering), for each ALT allele, in the same order as listed">"#,
        );

        // Pre-allocate genotype buffer (will be resized as needed)
        let genotype_buffer = Vec::with_capacity((header.sample_count() as usize) * 2);

        // Initialize writer based on compression tool
        // The tuple contains: (bcf_writer, isal_writer, header_view, compression_process, compression_process_compact, tee_process, fifo_path, fifo_path_full, fifo_path_compact)
        let (writer, isal_writer, stored_header, compression_process, compression_process_compact, tee_process, fifo_path, fifo_path_full, fifo_path_compact) = match compression_tool {
            CompressionTool::IsalDoubleBuffer => {
                // High-performance ISA-L double buffer mode
                // Create the double buffer writer
                let mut db_writer = DoubleBufferVcfWriter::new(output_vcf, threads)
                    .context("Failed to create ISA-L double buffer writer")?;

                // Generate and write VCF header
                let header_text = format_vcf_header(&out_header, header)?;
                db_writer.write_header(&header_text)
                    .context("Failed to write VCF header")?;

                // Clone the header for later use in formatting records
                let header_clone = header.clone();

                (None, Some(db_writer), Some(header_clone), None, None, None, None, None, None)
            }
            CompressionTool::Bcftools if make_compact && output_vcf_compact.is_some() => {
                // Parallel output mode: use tee to write both full and compact VCFs
                let compact_path = output_vcf_compact.unwrap();

                // Create three FIFOs: input (from rust-htslib), full output, compact output
                let fifo_input = std::env::temp_dir().join(format!("vcf_qc_{}_input.fifo", std::process::id()));
                let fifo_full = std::env::temp_dir().join(format!("vcf_qc_{}_full.fifo", std::process::id()));
                let fifo_compact = std::env::temp_dir().join(format!("vcf_qc_{}_compact.fifo", std::process::id()));

                for fifo in [&fifo_input, &fifo_full, &fifo_compact] {
                    let _ = std::fs::remove_file(fifo);
                    let status = Command::new("mkfifo")
                        .arg(fifo)
                        .status()
                        .context("Failed to create FIFO - is mkfifo available?")?;
                    if !status.success() {
                        return Err(anyhow::anyhow!("mkfifo failed"));
                    }
                    register_fifo(fifo.clone());
                }

                log::info!("Created FIFOs: input={:?}, full={:?}, compact={:?}", fifo_input, fifo_full, fifo_compact);

                // Start bcftools for full VCF (all FORMAT fields)
                // Use compression level 1 for speed - compression dominates runtime (30%+ in profiling)
                // Level 1 provides 2-3x faster compression with only 10-15% larger files
                let child_full = Command::new("bcftools")
                    .args([
                        "view",
                        "--write-index",
                        "--output-type", "z",
                        "--threads", &threads.to_string(),
                        "--compression-level", "1",
                        "--output", output_vcf.to_str().context("Invalid output path")?,
                        fifo_full.to_str().context("Invalid FIFO path")?,
                    ])
                    .stdin(Stdio::null())
                    .stdout(Stdio::inherit())
                    .stderr(Stdio::inherit())
                    .spawn()
                    .context("Failed to spawn bcftools process for full VCF")?;

                log::info!("Started bcftools for full VCF (PID: {})", child_full.id());

                // Start bcftools for compact VCF (keep only GT field using ^FORMAT/GT)
                let child_compact = Command::new("bcftools")
                    .args([
                        "annotate",
                        "--write-index",
                        "--output-type", "z",
                        "--threads", &threads.to_string(),
                        "--remove", "^FORMAT/GT",  // Keep only GT field
                        "--output", compact_path.to_str().context("Invalid compact output path")?,
                        fifo_compact.to_str().context("Invalid FIFO path")?,
                    ])
                    .stdin(Stdio::null())
                    .stdout(Stdio::inherit())
                    .stderr(Stdio::inherit())
                    .spawn()
                    .context("Failed to spawn bcftools process for compact VCF")?;

                log::info!("Started bcftools for compact VCF (PID: {})", child_compact.id());

                // Start tee process to duplicate stream from input FIFO to both output FIFOs
                // tee reads from fifo_input and writes to fifo_full, with stdout going to fifo_compact
                let child_tee = Command::new("sh")
                    .args([
                        "-c",
                        &format!(
                            "cat {} | tee {} > {}",
                            fifo_input.display(),
                            fifo_full.display(),
                            fifo_compact.display()
                        )
                    ])
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::inherit())
                    .spawn()
                    .context("Failed to spawn tee process")?;

                log::info!("Started tee process (PID: {})", child_tee.id());

                // Small delay to let all processes open their FIFOs
                std::thread::sleep(std::time::Duration::from_millis(300));

                // Create rust-htslib writer to input FIFO
                let fifo_writer = bcf::Writer::from_path(
                    &fifo_input,
                    &out_header,
                    true,  // uncompressed VCF
                    bcf::Format::Vcf,
                )?;

                (Some(fifo_writer), None, None, Some(child_full), Some(child_compact), Some(child_tee), Some(fifo_input), Some(fifo_full), Some(fifo_compact))
            }
            CompressionTool::Bcftools => {
                // Use FIFO approach for bcftools (most reliable)
                // Create temporary FIFO
                let fifo = std::env::temp_dir().join(format!(
                    "vcf_qc_{}.fifo",
                    std::process::id()
                ));

                // Remove if exists
                let _ = std::fs::remove_file(&fifo);

                // Create FIFO
                let status = Command::new("mkfifo")
                    .arg(&fifo)
                    .status()
                    .context("Failed to create FIFO - is mkfifo available?")?;

                if !status.success() {
                    return Err(anyhow::anyhow!("mkfifo failed"));
                }

                log::info!("Created FIFO at {:?}", fifo);

                // Register FIFO for cleanup on signal
                register_fifo(fifo.clone());

                // Start bcftools for single output (all FORMAT fields)
                // Use compression level 1 for speed - compression dominates runtime (30%+ in profiling)
                // Level 1 provides 2-3x faster compression with only 10-15% larger files
                let child = Command::new("bcftools")
                    .args([
                        "view",
                        "--write-index",
                        "--output-type", "z",
                        "--threads", &threads.to_string(),
                        "--compression-level", "1",
                        "--output", output_vcf.to_str().context("Invalid output path")?,
                        fifo.to_str().context("Invalid FIFO path")?,
                    ])
                    .stdin(Stdio::null())
                    .stdout(Stdio::inherit())
                    .stderr(Stdio::inherit())
                    .spawn()
                    .context("Failed to spawn bcftools process")?;

                log::info!("Started bcftools process (PID: {})", child.id());

                // Small delay to let bcftools open the FIFO
                std::thread::sleep(std::time::Duration::from_millis(100));

                // Create rust-htslib writer to FIFO
                let fifo_writer = bcf::Writer::from_path(
                    &fifo,
                    &out_header,
                    true,  // uncompressed VCF
                    bcf::Format::Vcf,
                )?;

                (Some(fifo_writer), None, None, Some(child), None, None, Some(fifo), None, None)
            }
            CompressionTool::Bgzip => {
                // Use FIFO approach for bgzip too (cleaner than stdin piping)
                let fifo = std::env::temp_dir().join(format!(
                    "vcf_qc_{}.fifo",
                    std::process::id()
                ));

                // Remove if exists
                let _ = std::fs::remove_file(&fifo);

                // Create FIFO
                let status = Command::new("mkfifo")
                    .arg(&fifo)
                    .status()
                    .context("Failed to create FIFO - is mkfifo available?")?;

                if !status.success() {
                    return Err(anyhow::anyhow!("mkfifo failed"));
                }

                log::info!("Created FIFO at {:?}", fifo);

                // Register FIFO for cleanup on signal
                register_fifo(fifo.clone());

                // Redirect bgzip output to file
                let output_file = std::fs::File::create(output_vcf)?;

                // Start bgzip reading from FIFO
                let mut child = Command::new("bgzip")
                    .args([
                        "--threads", &threads.to_string(),
                        "--stdout",
                        fifo.to_str().context("Invalid FIFO path")?,
                    ])
                    .stdout(Stdio::piped())
                    .stderr(Stdio::inherit())
                    .spawn()
                    .context("Failed to spawn bgzip process")?;

                // Redirect stdout to output file in background thread
                if let Some(stdout) = child.stdout.take() {
                    std::thread::spawn(move || {
                        std::io::copy(
                            &mut std::io::BufReader::new(stdout),
                            &mut std::io::BufWriter::new(output_file)
                        )
                    });
                }

                log::info!("Started bgzip process (PID: {})", child.id());

                // Small delay to let bgzip open the FIFO
                std::thread::sleep(std::time::Duration::from_millis(100));

                // Create rust-htslib writer to FIFO
                let fifo_writer = bcf::Writer::from_path(
                    &fifo,
                    &out_header,
                    true,  // uncompressed VCF
                    bcf::Format::Vcf,
                )?;

                (Some(fifo_writer), None, None, Some(child), None, None, Some(fifo), None, None)
            }
            CompressionTool::None => {
                // Use single-threaded rust-htslib compression
                let writer = bcf::Writer::from_path(
                    output_vcf,
                    &out_header,
                    false,  // uncompressed = false (use bgzip)
                    bcf::Format::Vcf,
                )?;
                (Some(writer), None, None, None, None, None, None, None, None)
            }
        };

        Ok(Self {
            writer,
            isal_writer,
            s3_writer: None,
            s3_output_uri: None,
            header_view: stored_header,
            output_path: output_vcf.clone(),
            output_path_compact: output_vcf_compact.cloned(),
            written_count: 0,
            genotype_buffer,
            compression_process,
            compression_process_compact,
            tee_process,
            compression_tool,
            fifo_path,
            fifo_path_full,
            fifo_path_compact,
            formatting_stats: VcfFormattingStats::new(),
        })
    }

    /// Write a single variant record to the VCF output.
    /// This modifies the BCF record in-place and writes it immediately.
    pub fn write_variant(
        &mut self,
        record: &mut bcf::Record,
        variant_record: &VariantRecord,
        masked_genotypes: &[bool],
    ) -> Result<()> {
        // Handle S3 mode (streaming compression for later upload)
        if let Some(ref mut s3_writer) = self.s3_writer {
            let header = self.header_view.as_ref()
                .context("Header view required for S3 mode")?;

            // Time VCF line formatting
            let format_start = std::time::Instant::now();
            let vcf_line = format_vcf_record(record, header, variant_record, masked_genotypes)?;
            let format_elapsed = format_start.elapsed();

            // Time buffer write
            let write_start = std::time::Instant::now();
            s3_writer.write_bytes(vcf_line.as_bytes())?;
            let write_elapsed = write_start.elapsed();

            // Update timing stats
            self.formatting_stats.format_time_us.fetch_add(
                format_elapsed.as_micros() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.write_time_us.fetch_add(
                write_elapsed.as_micros() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.bytes_formatted.fetch_add(
                vcf_line.len() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.variants_formatted.fetch_add(1, Ordering::Relaxed);

            self.written_count += 1;
            if self.written_count % 10000 == 0 {
                log::info!("Streaming {} variants for S3 upload", self.written_count);
            }
            return Ok(());
        }

        // Handle ISA-L local file mode (format as VCF text)
        if let Some(ref mut isal_writer) = self.isal_writer {
            let header = self.header_view.as_ref()
                .context("Header view required for ISA-L mode")?;

            // Time VCF line formatting
            let format_start = std::time::Instant::now();
            let vcf_line = format_vcf_record(record, header, variant_record, masked_genotypes)?;
            let format_elapsed = format_start.elapsed();

            // Time buffer write
            let write_start = std::time::Instant::now();
            isal_writer.write_bytes(vcf_line.as_bytes())?;
            let write_elapsed = write_start.elapsed();

            // Update timing stats
            self.formatting_stats.format_time_us.fetch_add(
                format_elapsed.as_micros() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.write_time_us.fetch_add(
                write_elapsed.as_micros() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.bytes_formatted.fetch_add(
                vcf_line.len() as u64,
                Ordering::Relaxed,
            );
            self.formatting_stats.variants_formatted.fetch_add(1, Ordering::Relaxed);

            self.written_count += 1;
            if self.written_count % 10000 == 0 {
                log::info!("Wrote {} variants to VCF (ISA-L)", self.written_count);
            }
            return Ok(());
        }

        // Legacy mode: modify BCF record and write via rust-htslib
        // Modify genotypes for failed QC samples
        let genotypes = record.genotypes()?;
        self.genotype_buffer.clear();

        for (sample_idx, &is_masked) in masked_genotypes.iter().enumerate() {
            if is_masked {
                // Set to missing: ./. (unphased missing)
                self.genotype_buffer.push(bcf::record::GenotypeAllele::UnphasedMissing);
                self.genotype_buffer.push(bcf::record::GenotypeAllele::UnphasedMissing);
            } else {
                // Keep original genotype
                let gt = genotypes.get(sample_idx);
                if let Some(a1) = gt.first() {
                    self.genotype_buffer.push(*a1);
                } else {
                    self.genotype_buffer.push(bcf::record::GenotypeAllele::UnphasedMissing);
                }
                if let Some(a2) = gt.get(1) {
                    self.genotype_buffer.push(*a2);
                } else {
                    self.genotype_buffer.push(bcf::record::GenotypeAllele::UnphasedMissing);
                }
            }
        }

        // Update genotypes in the record
        record.push_genotypes(&self.genotype_buffer)?;

        // Update INFO fields: AN, AC, AF
        record.push_info_integer(b"AN", &[variant_record.an])?;
        record.push_info_integer(b"AC", &variant_record.ac)?;
        let af_f32: Vec<f32> = variant_record.af.iter().map(|&f| f as f32).collect();
        record.push_info_float(b"AF", &af_f32)?;

        // Note: FORMAT field removal is handled by bcftools annotate in the compression pipeline
        // The record is written as-is, and bcftools removes unwanted fields during compression

        // Write using rust-htslib Writer (handles both file and FIFO)
        if let Some(ref mut writer) = self.writer {
            writer.write(record)?;
        }

        self.written_count += 1;

        if self.written_count % 10000 == 0 {
            log::info!("Wrote {} variants to VCF", self.written_count);
        }

        Ok(())
    }

    /// Finalize the VCF output by closing the writer and building the tabix index
    pub fn finalize(self) -> Result<()> {
        log::info!("Wrote {} variants to VCF", self.written_count);

        // Log VCF formatting timing breakdown (for ISA-L and S3 modes)
        if self.formatting_stats.variants_formatted.load(Ordering::Relaxed) > 0 {
            self.formatting_stats.log_summary();
        }

        // Use ManuallyDrop to prevent Drop from running
        let mut manual = ManuallyDrop::new(self);

        // Extract fields we need
        let compression_tool = manual.compression_tool;
        let compression_process = manual.compression_process.take();
        let compression_process_compact = manual.compression_process_compact.take();
        let tee_process = manual.tee_process.take();
        let fifo_path = manual.fifo_path.take();
        let fifo_path_full = manual.fifo_path_full.take();
        let fifo_path_compact = manual.fifo_path_compact.take();
        let output_path = manual.output_path.clone();
        let output_path_compact = manual.output_path_compact.clone();

        // Handle S3 upload mode (streaming multipart)
        let mut s3_writer = manual.s3_writer.take();
        let s3_output_uri = manual.s3_output_uri.take();
        if let (Some(ref mut writer), Some(ref s3_uri)) = (&mut s3_writer, &s3_output_uri) {
            log::info!("Finalizing streaming S3 upload to {}", s3_uri);

            // Streaming mode - data is being uploaded as it's compressed
            // Just need to finalize and wait for completion
            let bytes_uploaded = writer.finalize_streaming_s3()
                .context("Streaming S3 upload failed")?;

            log::info!(
                "Streaming S3 upload complete: {} bytes uploaded to {}",
                bytes_uploaded,
                s3_uri
            );

            log::info!("VCF output complete (streaming S3 upload)");
            return Ok(());
        }

        // Handle ISA-L local file mode (before dropping legacy writer)
        if compression_tool == CompressionTool::IsalDoubleBuffer {
            // Take ownership of the ISA-L writer and finalize it
            let isal_writer = manual.isal_writer.take();
            if let Some(writer) = isal_writer {
                writer.finalize()?;
            }

            // Build tabix index
            log::info!("Building tabix index...");
            bcf::index::build(
                output_path.to_str().context("Invalid output VCF path")?,
                None,
                0, // min_shift for tabix (0 is default)
                bcf::index::Type::Tbx,
            )?;

            log::info!("VCF output complete with index (ISA-L double buffer)");
            return Ok(());
        }

        // Legacy modes: Manually drop the writer to flush and close
        unsafe {
            std::ptr::drop_in_place(&mut manual.writer as *mut _);
        }

        match compression_tool {
            CompressionTool::IsalDoubleBuffer => {
                // Already handled above
                unreachable!()
            }
            CompressionTool::Bcftools if output_path_compact.is_some() => {
                // Parallel output mode: wait for tee + 2x bcftools
                log::info!("Waiting for parallel compression processes to finish...");

                // Wait for tee to finish first
                if let Some(mut child) = tee_process {
                    let status = child.wait()?;
                    if !status.success() {
                        log::warn!("tee exited with error: {}", status);
                    }
                }

                // Wait for both bcftools processes in parallel
                let mut full_status = Ok(());
                let mut compact_status = Ok(());

                if let Some(mut child) = compression_process {
                    log::info!("Waiting for full VCF compression and indexing...");
                    match child.wait() {
                        Ok(status) if !status.success() => {
                            full_status = Err(anyhow::anyhow!("bcftools for full VCF exited with error: {}", status));
                        }
                        Err(e) => {
                            full_status = Err(anyhow::anyhow!("Failed to wait for full VCF bcftools: {}", e));
                        }
                        _ => {}
                    }
                }

                if let Some(mut child) = compression_process_compact {
                    log::info!("Waiting for compact VCF compression and indexing...");
                    match child.wait() {
                        Ok(status) if !status.success() => {
                            compact_status = Err(anyhow::anyhow!("bcftools for compact VCF exited with error: {}", status));
                        }
                        Err(e) => {
                            compact_status = Err(anyhow::anyhow!("Failed to wait for compact VCF bcftools: {}", e));
                        }
                        _ => {}
                    }
                }

                // Clean up all FIFOs
                for ref f in [&fifo_path, &fifo_path_full, &fifo_path_compact].into_iter().flatten() {
                    unregister_fifo(f);
                    let _ = std::fs::remove_file(f);
                }

                // Check for errors
                full_status?;
                compact_status?;

                log::info!("VCF output complete:");
                log::info!("  - Full VCF: {:?}", output_path);
                log::info!("  - Compact VCF: {:?}", output_path_compact.unwrap());
            }
            CompressionTool::Bcftools => {
                // Wait for bcftools to finish (it builds the index automatically with --write-index)
                if let Some(mut child) = compression_process {
                    log::info!("Waiting for bcftools to finish compression and indexing...");
                    let status = child.wait()?;
                    if !status.success() {
                        return Err(anyhow::anyhow!("bcftools exited with error: {}", status));
                    }
                }

                // Clean up FIFO
                if let Some(ref fifo) = fifo_path {
                    unregister_fifo(fifo);
                    let _ = std::fs::remove_file(fifo);
                }

                log::info!("VCF output complete with index (bcftools)");
            }
            CompressionTool::Bgzip => {
                // Wait for bgzip to finish
                if let Some(mut child) = compression_process {
                    log::info!("Waiting for bgzip to finish compression...");
                    let status = child.wait()?;
                    if !status.success() {
                        return Err(anyhow::anyhow!("bgzip exited with error: {}", status));
                    }
                }

                // Clean up FIFO
                if let Some(ref fifo) = fifo_path {
                    unregister_fifo(fifo);
                    let _ = std::fs::remove_file(fifo);
                }

                // Build index using tabix (bgzip doesn't do this automatically)
                log::info!("Building tabix index...");
                bcf::index::build(
                    output_path.to_str().context("Invalid output VCF path")?,
                    None,
                    0, // min_shift for tabix (0 is default)
                    bcf::index::Type::Tbx,
                )?;

                log::info!("VCF output complete with index (bgzip + tabix)");
            }
            CompressionTool::None => {
                // Build index using tabix
                log::info!("Building tabix index...");
                bcf::index::build(
                    output_path.to_str().context("Invalid output VCF path")?,
                    None,
                    0, // min_shift for tabix (0 is default)
                    bcf::index::Type::Tbx,
                )?;

                log::info!("VCF output complete with index (rust-htslib)");
            }
        }

        Ok(())
    }
}
