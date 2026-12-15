//! Parsing one VCF data line into a `UnifiedVariant`.
//!
//! The parser holds the reader's parsing settings (sample subset, RNC, pass-through) and a
//! cache of the FORMAT parser for the last FORMAT string seen. It is `Clone + Send`, so each
//! parse thread can work with its own copy.

use anyhow::{bail, Result};
use std::sync::Arc;

use crate::variant_reader::{PassThroughData, UnifiedVariant};

use super::format::FormatParser;
use super::parser::VcfLine;

#[derive(Clone)]
pub(crate) struct RecordParser {
    /// Number of samples in the VCF header
    header_sample_count: usize,
    /// Samples to include, by header index (None = all)
    sample_mask: Option<Arc<[bool]>>,
    /// Number of samples in each parsed record (after the subset)
    output_count: usize,
    /// Whether to report empty-RNC haplotypes
    parse_rnc: bool,
    /// Whether to keep each record's raw samples for VCF output
    keep_passthrough: bool,
    /// FORMAT parser for `last_format`
    format_parser: Option<FormatParser>,
    /// Last FORMAT string seen (to detect changes)
    last_format: Vec<u8>,
}

impl RecordParser {
    pub(crate) fn new(header_sample_count: usize) -> Self {
        Self {
            header_sample_count,
            sample_mask: None,
            output_count: header_sample_count,
            parse_rnc: false,
            keep_passthrough: true,
            format_parser: None,
            last_format: Vec::new(),
        }
    }

    /// Parse only the samples whose `mask` entry is true (`mask` has one entry per header sample).
    pub(crate) fn set_sample_mask(&mut self, mask: Vec<bool>) {
        debug_assert_eq!(mask.len(), self.header_sample_count);
        self.output_count = mask.iter().filter(|&&keep| keep).count();
        self.sample_mask = Some(mask.into());
    }

    /// Report per-sample empty-RNC haplotypes (an error on any record whose FORMAT lacks RNC).
    pub(crate) fn enable_rnc(&mut self) {
        self.parse_rnc = true;
        // Rebuild the FORMAT parser with RNC enabled on the next record
        self.last_format.clear();
        self.format_parser = None;
    }

    /// Do not keep each record's raw samples (the caller writes no VCF).
    pub(crate) fn disable_passthrough(&mut self) {
        self.keep_passthrough = false;
    }

    /// Rebuild the FORMAT parser when `format` differs from the last FORMAT seen.
    fn update_format_parser(&mut self, format: &[u8]) -> Result<()> {
        if format != self.last_format.as_slice() {
            self.format_parser = Some(FormatParser::new(format)?.with_rnc(self.parse_rnc));
            self.last_format = format.to_vec();
        }
        Ok(())
    }

    /// Parse a VCF data line.
    pub(crate) fn parse(&mut self, line: &[u8]) -> Result<UnifiedVariant> {
        let vcf_line = VcfLine::parse(line)?;

        // Update FORMAT parser if needed
        self.update_format_parser(vcf_line.format())?;

        let format_parser = self.format_parser.as_ref().unwrap();

        if self.parse_rnc && !format_parser.has_rnc() {
            bail!(
                "RNC reporting was requested but the FORMAT field lacks RNC: {}",
                String::from_utf8_lossy(vcf_line.format())
            );
        }

        // Parse basic fields
        let chrom = String::from_utf8_lossy(vcf_line.chrom()).to_string();
        let pos = vcf_line.pos()?;
        let id = String::from_utf8_lossy(vcf_line.id()).to_string();
        let ref_allele = String::from_utf8_lossy(vcf_line.ref_allele()).to_string();

        let alt_alleles: Vec<String> = vcf_line
            .alt_alleles()
            .iter()
            .map(|a| String::from_utf8_lossy(a).to_string())
            .collect();

        let qual = vcf_line.qual();

        let filters = if vcf_line.passed_filters() {
            vec!["PASS".to_string()]
        } else {
            let filter = vcf_line.filter();
            if filter == b"." {
                Vec::new()
            } else {
                String::from_utf8_lossy(filter)
                    .split(';')
                    .map(|s| s.to_string())
                    .collect()
            }
        };

        let num_alleles = alt_alleles.len() + 1; // ref + alts

        // Pass-through (VCF output) only works without sample filtering
        let use_passthrough = self.keep_passthrough && self.sample_mask.is_none();

        let raw_samples_data = vcf_line.samples_data();
        let cols = format_parser.parse_samples(
            raw_samples_data,
            num_alleles,
            self.sample_mask.as_deref(),
            use_passthrough,
            self.output_count,
        );
        let passthrough = cols.offsets.map(|sample_offsets| PassThroughData {
            format: vcf_line.format().to_vec(),
            raw_samples: raw_samples_data.to_vec(),
            sample_offsets,
        });
        let ploidy = 2usize; // Assume diploid
        let ad = cols.ad.map(|v| (num_alleles, v));

        Ok(UnifiedVariant {
            chrom,
            pos,
            id,
            ref_allele,
            alt_alleles,
            qual,
            filters,
            gt: (ploidy, cols.gt),
            dp: cols.dp,
            gq: cols.gq,
            ad,
            rnc_empty: cols.rnc_empty,
            passthrough,
        })
    }
}
