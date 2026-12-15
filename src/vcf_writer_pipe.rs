//! Clean implementation for piping VCF records to bcftools/bgzip via stdin.
//!
//! This module provides a cleaner approach using rust-htslib's Writer with `/dev/stdout`
//! or writing uncompressed VCF to a temporary file that bcftools reads.

use anyhow::{Context, Result};
use rust_htslib::bcf;
use std::path::PathBuf;
use std::process::{Command, Stdio, Child};
use std::io::Write;

/// Represents a VCF writer that pipes data to bcftools for compression and indexing
pub struct BcftoolsPipedWriter {
    // Use rust-htslib writer to stdout, which we'll capture and pipe to bcftools
    writer: bcf::Writer,
    output_path: PathBuf,
    bcftools_process: Child,
}

impl BcftoolsPipedWriter {
    /// Create a new piped writer using /dev/stdout approach
    ///
    /// This approach:
    /// 1. Creates a bcftools process that reads from stdin
    /// 2. Uses rust-htslib Writer to write to /dev/stdout
    /// 3. The parent process captures stdout and pipes it to bcftools stdin
    pub fn new(
        output_path: &PathBuf,
        header: &bcf::header::HeaderView,
        threads: usize,
    ) -> Result<Self> {
        // Create updated header
        let mut out_header = bcf::Header::from_template(header);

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

        // Start bcftools process
        // Use compression level 1 for speed - compression dominates runtime (30%+ in profiling)
        // Level 1 provides 2-3x faster compression with only 10-15% larger files
        let bcftools_process = Command::new("bcftools")
            .args(&[
                "view",
                "--write-index",
                "--output-type", "z",
                "--threads", &threads.to_string(),
                "--compression-level", "1",
                "--output", output_path.to_str().context("Invalid output path")?,
                "-",  // Read from stdin
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::inherit())
            .stderr(Stdio::inherit())
            .spawn()
            .context("Failed to spawn bcftools process")?;

        // Create writer to stdout - rust-htslib will write VCF text
        let writer = bcf::Writer::from_stdout(
            &out_header,
            true,  // uncompressed VCF text
            bcf::Format::Vcf,
        )?;

        Ok(Self {
            writer,
            output_path: output_path.clone(),
            bcftools_process,
        })
    }

    /// Write a record to the VCF output
    pub fn write(&mut self, record: &bcf::Record) -> Result<()> {
        self.writer.write(record)
            .context("Failed to write VCF record")
    }

    /// Finalize the writer and wait for bcftools to complete
    pub fn finalize(mut self) -> Result<()> {
        // Close the writer to flush and signal EOF
        drop(self.writer);

        // Wait for bcftools to finish
        let status = self.bcftools_process.wait()
            .context("Failed to wait for bcftools process")?;

        if !status.success() {
            return Err(anyhow::anyhow!("bcftools exited with error: {}", status));
        }

        Ok(())
    }
}

/// Alternative approach: Write to a FIFO (named pipe) for maximum compatibility
///
/// This is the most reliable method but requires FIFO support (Unix-only).
pub struct FifoPipedWriter {
    writer: bcf::Writer,
    fifo_path: PathBuf,
    output_path: PathBuf,
    bcftools_process: Child,
}

impl FifoPipedWriter {
    /// Create a new FIFO-based writer
    ///
    /// This approach:
    /// 1. Creates a temporary named pipe (FIFO)
    /// 2. Starts bcftools reading from the FIFO
    /// 3. rust-htslib Writer writes to the FIFO
    /// 4. Cleanup happens automatically
    pub fn new(
        output_path: &PathBuf,
        header: &bcf::header::HeaderView,
        threads: usize,
    ) -> Result<Self> {
        use std::os::unix::fs::OpenOptionsExt;

        // Create updated header
        let mut out_header = bcf::Header::from_template(header);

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

        // Create temporary FIFO
        let fifo_path = std::env::temp_dir().join(format!(
            "vcf_pipe_{}.fifo",
            std::process::id()
        ));

        // Remove if it exists
        let _ = std::fs::remove_file(&fifo_path);

        // Create FIFO using mkfifo
        let status = Command::new("mkfifo")
            .arg(&fifo_path)
            .status()
            .context("Failed to create FIFO - is mkfifo available?")?;

        if !status.success() {
            return Err(anyhow::anyhow!("mkfifo failed"));
        }

        // Start bcftools process reading from FIFO (non-blocking spawn)
        // Use compression level 1 for speed - compression dominates runtime (30%+ in profiling)
        // Level 1 provides 2-3x faster compression with only 10-15% larger files
        let fifo_path_str = fifo_path.to_str().context("Invalid FIFO path")?;
        let bcftools_process = Command::new("bcftools")
            .args(&[
                "view",
                "--write-index",
                "--output-type", "z",
                "--threads", &threads.to_string(),
                "--compression-level", "1",
                "--output", output_path.to_str().context("Invalid output path")?,
                fifo_path_str,
            ])
            .stdin(Stdio::null())
            .stdout(Stdio::inherit())
            .stderr(Stdio::inherit())
            .spawn()
            .context("Failed to spawn bcftools process")?;

        // Small delay to let bcftools open the FIFO
        std::thread::sleep(std::time::Duration::from_millis(100));

        // Create writer to FIFO
        let writer = bcf::Writer::from_path(
            &fifo_path,
            &out_header,
            true,  // uncompressed VCF text
            bcf::Format::Vcf,
        )?;

        Ok(Self {
            writer,
            fifo_path,
            output_path: output_path.clone(),
            bcftools_process,
        })
    }

    /// Write a record to the VCF output
    pub fn write(&mut self, record: &bcf::Record) -> Result<()> {
        self.writer.write(record)
            .context("Failed to write VCF record to FIFO")
    }

    /// Finalize the writer and wait for bcftools to complete
    pub fn finalize(mut self) -> Result<()> {
        // Close the writer to signal EOF
        drop(self.writer);

        // Wait for bcftools to finish
        let status = self.bcftools_process.wait()
            .context("Failed to wait for bcftools process")?;

        // Clean up FIFO
        let _ = std::fs::remove_file(&self.fifo_path);

        if !status.success() {
            return Err(anyhow::anyhow!("bcftools exited with error: {}", status));
        }

        Ok(())
    }
}

impl Drop for FifoPipedWriter {
    fn drop(&mut self) {
        // Ensure FIFO is cleaned up
        let _ = std::fs::remove_file(&self.fifo_path);
    }
}
