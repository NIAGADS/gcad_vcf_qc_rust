//! VCF header parsing for the flash reader.
//!
//! Parses VCF header lines to extract:
//! - Sample names from the #CHROM line
//! - FORMAT field definitions (not strictly needed but useful for validation)

use anyhow::{bail, Result};
use std::collections::HashMap;

/// Parsed VCF header
pub struct VcfHeader {
    /// Sample names in order
    pub samples: Vec<String>,
    /// Number of samples
    pub sample_count: usize,
    /// Contig/chromosome names (if defined in header)
    pub contigs: Vec<String>,
    /// Map from sample name to index
    sample_index: HashMap<String, usize>,
    /// Raw header lines (excluding #CHROM) for preservation in output
    header_lines: Vec<Vec<u8>>,
}

impl VcfHeader {
    /// Parse VCF header from header lines
    pub fn parse(header_lines: &[&[u8]]) -> Result<Self> {
        let mut samples = Vec::new();
        let mut contigs = Vec::new();
        let mut raw_lines = Vec::new();

        for line in header_lines {
            // Store all header lines except #CHROM (which will be regenerated)
            if !line.starts_with(b"#CHROM") {
                raw_lines.push(line.to_vec());
            }

            if line.starts_with(b"##contig=") {
                // Parse contig line: ##contig=<ID=chr1,...>
                if let Some(id) = Self::extract_contig_id(line) {
                    contigs.push(id);
                }
            } else if line.starts_with(b"#CHROM") {
                // Parse sample names from #CHROM line
                samples = Self::parse_chrom_line(line)?;
            }
        }

        if samples.is_empty() {
            bail!("No samples found in VCF header (missing #CHROM line?)");
        }

        let sample_count = samples.len();
        let sample_index: HashMap<String, usize> = samples
            .iter()
            .enumerate()
            .map(|(i, s)| (s.clone(), i))
            .collect();

        Ok(Self {
            samples,
            sample_count,
            contigs,
            sample_index,
            header_lines: raw_lines,
        })
    }

    /// Parse #CHROM line to extract sample names
    fn parse_chrom_line(line: &[u8]) -> Result<Vec<String>> {
        // #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1\tSample2\t...
        let line_str = std::str::from_utf8(line)?;
        let fields: Vec<&str> = line_str.split('\t').collect();

        if fields.len() < 10 {
            bail!("Invalid #CHROM line: expected at least 10 fields, got {}", fields.len());
        }

        // Validate fixed columns
        if fields[0] != "#CHROM" {
            bail!("Invalid #CHROM line: first field should be '#CHROM'");
        }

        // Sample names start at column 9 (0-indexed)
        let samples: Vec<String> = fields[9..].iter().map(|s| s.to_string()).collect();

        Ok(samples)
    }

    /// Extract contig ID from ##contig line
    fn extract_contig_id(line: &[u8]) -> Option<String> {
        // ##contig=<ID=chr1,length=...>
        let line_str = std::str::from_utf8(line).ok()?;
        let start = line_str.find("ID=")? + 3;
        let rest = &line_str[start..];
        let end = rest.find(|c| c == ',' || c == '>')?;
        Some(rest[..end].to_string())
    }

    /// Get sample index by name
    pub fn sample_index(&self, name: &str) -> Option<usize> {
        self.sample_index.get(name).copied()
    }

    /// Get sample name by index
    pub fn sample_name(&self, index: usize) -> Option<&str> {
        self.samples.get(index).map(|s| s.as_str())
    }

    /// Get raw header lines (for preservation in output VCF)
    pub fn header_lines(&self) -> &[Vec<u8>] {
        &self.header_lines
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_chrom_line() {
        let line = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1\tSample2\tSample3";
        let samples = VcfHeader::parse_chrom_line(line).unwrap();
        assert_eq!(samples, vec!["Sample1", "Sample2", "Sample3"]);
    }

    #[test]
    fn test_extract_contig_id() {
        let line = b"##contig=<ID=chr1,length=249250621>";
        assert_eq!(VcfHeader::extract_contig_id(line), Some("chr1".to_string()));
    }
}
