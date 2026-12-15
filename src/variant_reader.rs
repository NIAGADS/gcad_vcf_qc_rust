//! Unified variant reader trait for format-agnostic variant processing.
//!
//! This module provides a trait-based abstraction over different variant file formats
//! (VCF, SAV, etc.) to allow a single processing pipeline for all formats.

use anyhow::{Context, Result};
use rust_htslib::bcf::{self, Read};
use std::collections::HashSet;
use std::path::Path;
use url::Url;

/// Unified variant representation that can be created from any format
#[derive(Debug, Clone)]
pub struct UnifiedVariant {
    /// Chromosome name
    pub chrom: String,
    /// Position (1-based)
    pub pos: u32,
    /// Variant ID (rsID or .)
    pub id: String,
    /// Reference allele
    pub ref_allele: String,
    /// Alternate alleles
    pub alt_alleles: Vec<String>,
    /// Quality score
    pub qual: f32,
    /// Filter strings (empty or ["PASS"] for passing)
    pub filters: Vec<String>,
    /// Genotype data: (ploidy, flat array of allele indices)
    /// Array length is sample_count * ploidy
    /// Values: -1 for missing, 0 for ref, 1+ for alt alleles
    pub gt: (usize, Vec<i8>),
    /// Depth per sample (DP field)
    pub dp: Vec<i32>,
    /// Genotype quality per sample (GQ field)
    pub gq: Vec<i32>,
    /// Optional allelic depth: (n_alleles, flat array)
    /// Array length is sample_count * n_alleles
    pub ad: Option<(usize, Vec<i32>)>,
    /// Per-sample bitmask of haplotypes whose RNC (reason for no call) is empty
    /// (`RNC_HAP1_EMPTY` | `RNC_HAP2_EMPTY`). `Some` only when RNC parsing was
    /// enabled via `VariantReader::enable_rnc`; one entry per parsed sample.
    pub rnc_empty: Option<Vec<u8>>,
    /// Pass-through data for fast VCF output (optional)
    /// Contains raw sample bytes and FORMAT string for direct copying
    pub passthrough: Option<PassThroughData>,
}

/// Pass-through data for fast VCF output.
/// Instead of re-formatting every field, we keep raw bytes and copy them directly.
#[derive(Debug, Clone)]
pub struct PassThroughData {
    /// Raw FORMAT string (e.g., "GT:DP:AD:SB:GQ:PL:RNC")
    pub format: Vec<u8>,
    /// Raw sample data bytes (tab-separated samples)
    pub raw_samples: Vec<u8>,
    /// Start offset of each sample within raw_samples
    /// Length is sample_count + 1 (last entry is end of data)
    pub sample_offsets: Vec<u32>,
}

impl UnifiedVariant {
    /// Get the number of alternate alleles
    pub fn num_alts(&self) -> usize {
        self.alt_alleles.len()
    }

    /// Determine variant type based on ref/alt alleles
    pub fn variant_type(&self) -> String {
        if self.alt_alleles.is_empty() {
            return "Unknown".to_string();
        }

        let alt = &self.alt_alleles[0];
        if self.ref_allele.len() == 1 && alt.len() == 1 {
            "SNV".to_string()
        } else if self.ref_allele.len() < alt.len() {
            "Insertion".to_string()
        } else if self.ref_allele.len() > alt.len() {
            "Deletion".to_string()
        } else {
            "MNP".to_string()
        }
    }

    /// Check if variant passes filters (empty or PASS)
    pub fn passes_filters(&self) -> bool {
        self.filters.is_empty() || self.filters == vec!["PASS".to_string()]
    }
}

/// Trait for reading variants from any supported format
pub trait VariantReader {
    /// Get the list of sample names in the file
    fn samples(&self) -> Vec<String>;

    /// Get the number of samples
    fn sample_count(&self) -> usize;

    /// Subset samples to only those in the provided list
    /// Returns the list of sample names that were found and will be included
    fn subset_samples(&mut self, sample_ids: &HashSet<String>) -> Result<Vec<String>>;

    /// Set a genomic region to read from (requires index)
    /// Format: chrom, start (1-based), end (1-based inclusive)
    fn set_region(&mut self, chrom: &str, start: u64, end: u64) -> Result<()>;

    /// Read the next variant from the file
    /// Returns None at end of file
    fn next_variant(&mut self) -> Result<Option<UnifiedVariant>>;

    /// Check if the reader supports indexed region queries
    fn supports_regions(&self) -> bool;

    /// Check if the reader supports VCF output (writing modified records)
    fn supports_vcf_output(&self) -> bool;

    /// Get raw VCF header lines for preservation in output
    /// Returns header lines as bytes (excluding #CHROM line)
    fn header_lines(&self) -> Vec<Vec<u8>>;

    /// Report per-sample empty-RNC haplotypes in `UnifiedVariant::rnc_empty`.
    /// Only the flash readers can supply RNC.
    fn enable_rnc(&mut self) -> Result<()> {
        anyhow::bail!(
            "reading RNC (needed for varoco-masked exports) requires the flash VCF reader; \
             rerun with --flash (the htslib and SAV readers cannot supply RNC)"
        )
    }

    /// The caller writes no VCF, so `UnifiedVariant::passthrough` (a copy of each record's raw
    /// samples) is not needed. Readers that never fill it ignore this.
    fn disable_passthrough(&mut self) -> Result<()> {
        Ok(())
    }
}

/// Helper to parse a region string like "chr1:1000-2000"
pub fn parse_region_string(region: &str) -> Result<(String, u64, u64)> {
    let parts: Vec<&str> = region.split(':').collect();
    if parts.len() != 2 {
        anyhow::bail!("Invalid region format. Expected chr:start-end, got: {}", region);
    }

    let chrom = parts[0].to_string();
    let pos_parts: Vec<&str> = parts[1].split('-').collect();
    if pos_parts.len() != 2 {
        anyhow::bail!("Invalid region format. Expected chr:start-end, got: {}", region);
    }

    let start: u64 = pos_parts[0].parse()
        .map_err(|_| anyhow::anyhow!("Invalid region start position: {}", pos_parts[0]))?;
    let end: u64 = pos_parts[1].parse()
        .map_err(|_| anyhow::anyhow!("Invalid region end position: {}", pos_parts[1]))?;

    Ok((chrom, start, end))
}

/// Helper to check if a path is a remote URL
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

/// Internal enum to hold either a regular or indexed VCF reader
enum VcfReaderInner {
    Regular(bcf::Reader),
    Indexed(bcf::IndexedReader),
}

/// VCF file reader implementing the VariantReader trait
pub struct VcfUnifiedReader {
    inner: VcfReaderInner,
    record: bcf::Record,
    sample_names: Vec<String>,
    chr_cache: std::collections::HashMap<u32, String>,
}

impl VcfUnifiedReader {
    /// Open a VCF file for reading (whole file, no region)
    pub fn new(path: &Path) -> Result<Self> {
        let reader = if is_remote_url(path) {
            let vcf_str = path.to_str().context("Invalid VCF path")?;
            let url = Url::parse(vcf_str)
                .context(format!("Failed to parse URL: {}", vcf_str))?;
            bcf::Reader::from_url(&url).context("Failed to open VCF file from URL")?
        } else {
            bcf::Reader::from_path(path).context("Failed to open VCF file")?
        };

        let sample_names: Vec<String> = reader
            .header()
            .samples()
            .iter()
            .map(|s| String::from_utf8_lossy(s).to_string())
            .collect();

        let record = reader.empty_record();

        Ok(Self {
            inner: VcfReaderInner::Regular(reader),
            record,
            sample_names,
            chr_cache: std::collections::HashMap::new(),
        })
    }

    /// Open a VCF file with index for region queries
    pub fn new_indexed(path: &Path) -> Result<Self> {
        let reader = if is_remote_url(path) {
            let vcf_str = path.to_str().context("Invalid VCF path")?;
            let url = Url::parse(vcf_str)
                .context(format!("Failed to parse URL: {}", vcf_str))?;
            bcf::IndexedReader::from_url(&url).context("Failed to open VCF file from URL with index")?
        } else {
            bcf::IndexedReader::from_path(path).context("Failed to open VCF file with index")?
        };

        let sample_names: Vec<String> = reader
            .header()
            .samples()
            .iter()
            .map(|s| String::from_utf8_lossy(s).to_string())
            .collect();

        let record = reader.empty_record();

        Ok(Self {
            inner: VcfReaderInner::Indexed(reader),
            record,
            sample_names,
            chr_cache: std::collections::HashMap::new(),
        })
    }

    /// Get the header (needed for VCF output)
    pub fn header(&self) -> &bcf::header::HeaderView {
        match &self.inner {
            VcfReaderInner::Regular(r) => r.header(),
            VcfReaderInner::Indexed(r) => r.header(),
        }
    }

    /// Get the current record (needed for VCF output)
    pub fn current_record(&self) -> &bcf::Record {
        &self.record
    }

    /// Get mutable reference to current record (needed for VCF output)
    pub fn current_record_mut(&mut self) -> &mut bcf::Record {
        &mut self.record
    }

    /// Get chromosome name from rid, with caching
    fn get_chrom_name(&mut self, rid: u32) -> String {
        if let Some(name) = self.chr_cache.get(&rid) {
            return name.clone();
        }

        let header = match &self.inner {
            VcfReaderInner::Regular(r) => r.header(),
            VcfReaderInner::Indexed(r) => r.header(),
        };

        let name = String::from_utf8_lossy(header.rid2name(rid).unwrap_or(b"unknown")).to_string();
        self.chr_cache.insert(rid, name.clone());
        name
    }
}

impl VariantReader for VcfUnifiedReader {
    fn samples(&self) -> Vec<String> {
        self.sample_names.clone()
    }

    fn sample_count(&self) -> usize {
        self.sample_names.len()
    }

    fn subset_samples(&mut self, sample_ids: &HashSet<String>) -> Result<Vec<String>> {
        // For VCF, we don't actually subset at the reader level
        // The filtering happens during processing
        // Return the list of matching samples
        let matched: Vec<String> = self.sample_names
            .iter()
            .filter(|s| sample_ids.contains(*s))
            .cloned()
            .collect();

        if matched.is_empty() {
            anyhow::bail!("No samples from the sample list were found in the VCF file");
        }

        Ok(matched)
    }

    fn set_region(&mut self, chrom: &str, start: u64, end: u64) -> Result<()> {
        match &mut self.inner {
            VcfReaderInner::Indexed(reader) => {
                let header = reader.header();
                let rid = header.name2rid(chrom.as_bytes())
                    .map_err(|_| anyhow::anyhow!("Chromosome '{}' not found in VCF header", chrom))?;

                // Convert to 0-based coordinates for htslib
                let start_0based = if start > 0 { start - 1 } else { 0 };

                reader.fetch(rid, start_0based, Some(end))
                    .context(format!("Failed to fetch region {}:{}-{}", chrom, start, end))?;

                Ok(())
            }
            VcfReaderInner::Regular(_) => {
                anyhow::bail!("Region queries require an indexed VCF reader")
            }
        }
    }

    fn next_variant(&mut self) -> Result<Option<UnifiedVariant>> {
        // Read the next record
        let read_result = match &mut self.inner {
            VcfReaderInner::Regular(r) => r.read(&mut self.record),
            VcfReaderInner::Indexed(r) => r.read(&mut self.record),
        };

        match read_result {
            Some(Ok(())) => {}
            Some(Err(e)) => return Err(anyhow::anyhow!("Error reading VCF record: {}", e)),
            None => return Ok(None),
        }

        // Extract variant information from record
        let rid = self.record.rid().unwrap_or(0);
        let chrom = self.get_chrom_name(rid);
        let pos = (self.record.pos() + 1) as u32; // Convert to 1-based

        // Get ID
        let id = self.record.id();
        let id_str = String::from_utf8_lossy(&id).to_string();

        // Get alleles
        let alleles = self.record.alleles();
        let ref_allele = String::from_utf8_lossy(alleles[0]).to_string();
        let alt_alleles: Vec<String> = alleles[1..]
            .iter()
            .map(|a| String::from_utf8_lossy(a).to_string())
            .collect();

        // Get quality
        let qual = self.record.qual();

        // Get filters
        let header = match &self.inner {
            VcfReaderInner::Regular(r) => r.header(),
            VcfReaderInner::Indexed(r) => r.header(),
        };
        let filters: Vec<String> = self.record.filters()
            .map(|f| String::from_utf8_lossy(&header.id_to_name(f)).to_string())
            .collect();

        // Get GT (genotypes)
        let gt_result = self.record.genotypes();
        let (ploidy, gt_data) = match gt_result {
            Ok(gts) => {
                let sample_count = self.sample_names.len();
                if sample_count == 0 {
                    (2, vec![])
                } else {
                    // Determine ploidy from first sample
                    let first_gt = gts.get(0);
                    let ploidy = first_gt.len();

                    let mut data = Vec::with_capacity(sample_count * ploidy);
                    for i in 0..sample_count {
                        let gt = gts.get(i);
                        for j in 0..ploidy {
                            let allele = gt.get(j);
                            match allele {
                                Some(rust_htslib::bcf::record::GenotypeAllele::Unphased(a)) |
                                Some(rust_htslib::bcf::record::GenotypeAllele::Phased(a)) => {
                                    data.push(*a as i8);
                                }
                                Some(rust_htslib::bcf::record::GenotypeAllele::UnphasedMissing) |
                                Some(rust_htslib::bcf::record::GenotypeAllele::PhasedMissing) |
                                None => {
                                    data.push(-1);
                                }
                            }
                        }
                    }
                    (ploidy, data)
                }
            }
            Err(_) => (2, vec![-1i8; self.sample_names.len() * 2]),
        };

        // Get DP (depth)
        let dp: Vec<i32> = match self.record.format(b"DP").integer() {
            Ok(dp_values) => {
                dp_values.iter().map(|v| v.first().copied().unwrap_or(0)).collect()
            }
            Err(_) => {
                anyhow::bail!("DP field not found in variant - this field is required for QC");
            }
        };

        // Get GQ (genotype quality)
        let gq: Vec<i32> = match self.record.format(b"GQ").integer() {
            Ok(gq_values) => {
                gq_values.iter().map(|v| v.first().copied().unwrap_or(0)).collect()
            }
            Err(_) => {
                anyhow::bail!("GQ field not found in variant - this field is required for QC");
            }
        };

        // Get AD (allelic depth) - optional
        let ad: Option<(usize, Vec<i32>)> = match self.record.format(b"AD").integer() {
            Ok(ad_values) => {
                let n_alleles = alleles.len();
                let sample_count = self.sample_names.len();
                let mut flat_ad = Vec::with_capacity(sample_count * n_alleles);
                for sample_ad in ad_values.iter() {
                    for i in 0..n_alleles {
                        flat_ad.push(sample_ad.get(i).copied().unwrap_or(0));
                    }
                }
                Some((n_alleles, flat_ad))
            }
            Err(_) => None,
        };

        Ok(Some(UnifiedVariant {
            chrom,
            pos,
            id: id_str,
            ref_allele,
            alt_alleles,
            qual,
            filters,
            gt: (ploidy, gt_data),
            dp,
            gq,
            ad,
            rnc_empty: None,
            passthrough: None, // VcfUnifiedReader doesn't support pass-through
        }))
    }

    fn supports_regions(&self) -> bool {
        matches!(self.inner, VcfReaderInner::Indexed(_))
    }

    fn supports_vcf_output(&self) -> bool {
        true // VCF input can produce VCF output
    }

    fn header_lines(&self) -> Vec<Vec<u8>> {
        // VcfUnifiedReader is not currently used in the unified variant processing path.
        // The standard VCF path uses StreamingVcfWriter which preserves headers natively.
        // Return empty to fall back to default header generation.
        Vec::new()
    }
}
