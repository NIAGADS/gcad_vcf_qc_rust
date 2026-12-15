//! Zero-copy VCF line parser using SIMD for delimiter finding.
//!
//! VCF line format:
//! CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1\tSample2\t...
//!   0     1    2   3    4    5      6      7      8       9        10

use anyhow::{bail, Result};
use memchr::arch::all::memchr::One;
use std::sync::LazyLock;

/// Pre-built tab finder for zero construction overhead
static TAB_FINDER: LazyLock<One> = LazyLock::new(|| One::new(b'\t'));

/// Zero-copy VCF line parser.
///
/// Stores offsets into the original line buffer to avoid allocations.
pub struct VcfLine<'a> {
    /// Raw line data (reference to buffer)
    raw: &'a [u8],
    /// Field offsets: positions of first byte after each tab
    /// [0] = start of CHROM (always 0)
    /// [1] = start of POS
    /// [2] = start of ID
    /// [3] = start of REF
    /// [4] = start of ALT
    /// [5] = start of QUAL
    /// [6] = start of FILTER
    /// [7] = start of INFO
    /// [8] = start of FORMAT
    /// [9] = start of first sample
    field_offsets: [u32; 10],
    /// End of the last fixed field (after FORMAT)
    samples_start: u32,
}

impl<'a> VcfLine<'a> {
    /// Parse a VCF line, finding field offsets using SIMD.
    pub fn parse(line: &'a [u8]) -> Result<Self> {
        let mut offsets = [0u32; 10];
        let mut pos = 0usize;

        // Find first 9 tabs (fields 0-8) using pre-built finder
        for i in 1..10 {
            match TAB_FINDER.find(&line[pos..]) {
                Some(tab_pos) => {
                    pos += tab_pos + 1;
                    offsets[i] = pos as u32;
                }
                None => {
                    bail!("Invalid VCF line: expected at least 10 fields, found {} tabs", i - 1);
                }
            }
        }

        Ok(Self {
            raw: line,
            field_offsets: offsets,
            samples_start: offsets[9],
        })
    }

    /// Get CHROM field as bytes
    #[inline]
    pub fn chrom(&self) -> &'a [u8] {
        &self.raw[0..self.field_offsets[1] as usize - 1]
    }

    /// Get POS field as u32 (1-based position)
    #[inline]
    pub fn pos(&self) -> Result<u32> {
        let start = self.field_offsets[1] as usize;
        let end = self.field_offsets[2] as usize - 1;
        let bytes = &self.raw[start..end];

        // Use atoi_simd for fast parsing
        atoi_simd::parse::<u32>(bytes)
            .map_err(|_| anyhow::anyhow!("Invalid POS field: {:?}", std::str::from_utf8(bytes)))
    }

    /// Get ID field as bytes
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        let start = self.field_offsets[2] as usize;
        let end = self.field_offsets[3] as usize - 1;
        &self.raw[start..end]
    }

    /// Get REF field as bytes
    #[inline]
    pub fn ref_allele(&self) -> &'a [u8] {
        let start = self.field_offsets[3] as usize;
        let end = self.field_offsets[4] as usize - 1;
        &self.raw[start..end]
    }

    /// Get ALT field as bytes (may contain multiple alleles separated by commas)
    #[inline]
    pub fn alt_field(&self) -> &'a [u8] {
        let start = self.field_offsets[4] as usize;
        let end = self.field_offsets[5] as usize - 1;
        &self.raw[start..end]
    }

    /// Parse ALT field into individual alleles
    pub fn alt_alleles(&self) -> Vec<&'a [u8]> {
        let alt = self.alt_field();
        if alt == b"." {
            return Vec::new();
        }

        let mut alleles = Vec::new();
        let mut start = 0;

        for i in 0..alt.len() {
            if alt[i] == b',' {
                alleles.push(&alt[start..i]);
                start = i + 1;
            }
        }
        alleles.push(&alt[start..]);

        alleles
    }

    /// Get QUAL field as f32
    #[inline]
    pub fn qual(&self) -> f32 {
        let start = self.field_offsets[5] as usize;
        let end = self.field_offsets[6] as usize - 1;
        let bytes = &self.raw[start..end];

        if bytes == b"." {
            return f32::NAN;
        }

        // Parse float - not SIMD accelerated but QUAL is a single value
        std::str::from_utf8(bytes)
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(f32::NAN)
    }

    /// Get FILTER field as bytes
    #[inline]
    pub fn filter(&self) -> &'a [u8] {
        let start = self.field_offsets[6] as usize;
        let end = self.field_offsets[7] as usize - 1;
        &self.raw[start..end]
    }

    /// Check if variant passed all filters
    #[inline]
    pub fn passed_filters(&self) -> bool {
        let filter = self.filter();
        filter == b"." || filter == b"PASS"
    }

    /// Get INFO field as bytes
    #[inline]
    pub fn info(&self) -> &'a [u8] {
        let start = self.field_offsets[7] as usize;
        let end = self.field_offsets[8] as usize - 1;
        &self.raw[start..end]
    }

    /// Get FORMAT field as bytes
    #[inline]
    pub fn format(&self) -> &'a [u8] {
        let start = self.field_offsets[8] as usize;
        let end = self.field_offsets[9] as usize - 1;
        &self.raw[start..end]
    }

    /// Get the samples portion of the line (everything after FORMAT)
    #[inline]
    pub fn samples_data(&self) -> &'a [u8] {
        &self.raw[self.samples_start as usize..]
    }

    /// Iterate over sample fields
    #[cfg(test)]
    pub fn samples(&self) -> SampleIterator<'a> {
        SampleIterator {
            data: self.samples_data(),
            pos: 0,
        }
    }
}

/// Iterator over sample fields in a VCF line (the flash readers parse the samples data with
/// `FormatParser::parse_samples`; this is the test reference)
#[cfg(test)]
pub struct SampleIterator<'a> {
    data: &'a [u8],
    pos: usize,
}

#[cfg(test)]
impl<'a> Iterator for SampleIterator<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<Self::Item> {
        if self.pos >= self.data.len() {
            return None;
        }

        // Find next tab or end using pre-built finder
        let start = self.pos;
        match TAB_FINDER.find(&self.data[start..]) {
            Some(tab_pos) => {
                self.pos = start + tab_pos + 1;
                Some(&self.data[start..start + tab_pos])
            }
            None => {
                self.pos = self.data.len();
                Some(&self.data[start..])
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_vcf_line() {
        let line = b"chr1\t12345\trs123\tA\tG\t99.9\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/1:45:85";
        let parsed = VcfLine::parse(line).unwrap();

        assert_eq!(parsed.chrom(), b"chr1");
        assert_eq!(parsed.pos().unwrap(), 12345);
        assert_eq!(parsed.id(), b"rs123");
        assert_eq!(parsed.ref_allele(), b"A");
        assert_eq!(parsed.alt_field(), b"G");
        assert_eq!(parsed.qual(), 99.9);
        assert_eq!(parsed.filter(), b"PASS");
        assert!(parsed.passed_filters());
        assert_eq!(parsed.info(), b".");
        assert_eq!(parsed.format(), b"GT:DP:GQ");
    }

    #[test]
    fn test_alt_alleles() {
        let line = b"chr1\t100\t.\tA\tG,T,C\t.\t.\t.\tGT\t0/1";
        let parsed = VcfLine::parse(line).unwrap();
        let alts = parsed.alt_alleles();
        assert_eq!(alts, vec![b"G".as_slice(), b"T".as_slice(), b"C".as_slice()]);
    }

    #[test]
    fn test_sample_iterator() {
        let line = b"chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1";
        let parsed = VcfLine::parse(line).unwrap();
        let samples: Vec<_> = parsed.samples().collect();
        assert_eq!(samples, vec![b"0/0".as_slice(), b"0/1".as_slice(), b"1/1".as_slice()]);
    }
}
