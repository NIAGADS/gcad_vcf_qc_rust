//! SIMD-accelerated FORMAT field parser.
//!
//! The FORMAT field is the main bottleneck (37.74% of runtime in profiling).
//! This module provides fast parsing of GT, DP, GQ, and AD fields using:
//! - memchr for SIMD delimiter finding
//! - atoi_simd for SIMD integer parsing
//! - Fast-path for common genotype patterns

use anyhow::{bail, Result};

/// Bit set in an RNC mask when haplotype 1's reason-for-no-call is empty (`.`).
pub const RNC_HAP1_EMPTY: u8 = 0b01;
/// Bit set in an RNC mask when haplotype 2's reason-for-no-call is empty (`.`).
pub const RNC_HAP2_EMPTY: u8 = 0b10;

/// Parse an RNC field (`Number=2,Type=Character`, e.g. `.,.`, `1,1`, `D,.`)
/// into a bitmask of which haplotypes have an empty reason-for-no-call.
///
/// A lone `.` (or empty field) means both haplotypes are empty.
#[inline]
pub fn parse_rnc_empty(field: &[u8]) -> u8 {
    let is_empty = |h: &[u8]| h.is_empty() || h == b".";
    match field.iter().position(|&b| b == b',') {
        Some(comma) => {
            let mut mask = 0;
            if is_empty(&field[..comma]) {
                mask |= RNC_HAP1_EMPTY;
            }
            if is_empty(&field[comma + 1..]) {
                mask |= RNC_HAP2_EMPTY;
            }
            mask
        }
        None if is_empty(field) => RNC_HAP1_EMPTY | RNC_HAP2_EMPTY,
        // A single non-empty value covers haplotype 1 only; haplotype 2 is absent.
        None => RNC_HAP2_EMPTY,
    }
}

/// Parsed sample data (test reference for `parse_samples`)
#[cfg(test)]
#[derive(Debug, Clone, Default)]
pub struct SampleData {
    /// Genotype alleles (-1 = missing, 0 = ref, 1+ = alt)
    pub gt: (i8, i8),
    /// Is genotype phased?
    pub phased: bool,
    /// Read depth (DP)
    pub dp: i32,
    /// Genotype quality (GQ)
    pub gq: i32,
    /// Allelic depths (AD) - one per allele including ref
    pub ad: Option<Vec<i32>>,
}

/// The fields [`FormatParser::parse_samples`] reads (GT, DP, GQ, AD, RNC) must be among
/// the first this many FORMAT fields.
const MAX_READ_FIELDS: usize = 32;

/// The per-sample values of one record, from [`FormatParser::parse_samples`].
#[derive(Debug, Default, PartialEq)]
pub struct SampleColumns {
    /// Two alleles per included sample (-1 = missing)
    pub gt: Vec<i8>,
    /// DP per included sample (0 when missing)
    pub dp: Vec<i32>,
    /// GQ per included sample (0 when missing)
    pub gq: Vec<i32>,
    /// AD values of each included sample (`num_alleles` each), when the FORMAT has AD
    pub ad: Option<Vec<i32>>,
    /// RNC empty mask per included sample, when RNC parsing is enabled
    pub rnc_empty: Option<Vec<u8>>,
    /// Start offset of every sample (included or not) in the samples data, then the end of
    /// the last sample; only when requested (VCF pass-through)
    pub offsets: Option<Vec<u32>>,
}

/// FORMAT field parser configured for a specific FORMAT string
#[derive(Clone)]
pub struct FormatParser {
    /// Number of leading fields `parse_samples` reads (up to the last of GT, DP, GQ, AD and,
    /// when enabled, RNC)
    read_fields: usize,
    /// Index of GT field in FORMAT (usually 0)
    gt_idx: Option<u8>,
    /// Index of DP field in FORMAT
    dp_idx: Option<u8>,
    /// Index of GQ field in FORMAT
    gq_idx: Option<u8>,
    /// Index of AD field in FORMAT
    ad_idx: Option<u8>,
    /// Index of RNC field in FORMAT
    rnc_idx: Option<u8>,
    /// Whether RNC parsing was requested (see `with_rnc`)
    parse_rnc: bool,
    /// Total number of fields (read by the per-sample parser kept for tests)
    #[cfg_attr(not(test), allow(dead_code))]
    field_count: u8,
    /// Whether AD is present
    has_ad: bool,
}

impl FormatParser {
    /// Create a new FORMAT parser from a FORMAT field string.
    /// FORMAT field looks like: "GT:DP:GQ:AD" or "GT:DP:GQ" etc.
    pub fn new(format: &[u8]) -> Result<Self> {
        let mut gt_idx = None;
        let mut dp_idx = None;
        let mut gq_idx = None;
        let mut ad_idx = None;
        let mut rnc_idx = None;

        let mut pos = 0;
        let mut idx = 0u8;

        while pos < format.len() {
            // Find end of current field (colon or end)
            let end = match find_colon(&format[pos..]) {
                Some(colon_pos) => pos + colon_pos,
                None => format.len(),
            };

            let field = &format[pos..end];

            match field {
                b"GT" => gt_idx = Some(idx),
                b"DP" => dp_idx = Some(idx),
                b"GQ" => gq_idx = Some(idx),
                b"AD" => ad_idx = Some(idx),
                b"RNC" => rnc_idx = Some(idx),
                _ => {} // Ignore other fields
            }

            idx += 1;
            pos = end + 1; // Skip colon
        }

        if gt_idx.is_none() {
            bail!("FORMAT field must contain GT");
        }

        if [gt_idx, dp_idx, gq_idx, ad_idx, rnc_idx]
            .iter()
            .flatten()
            .any(|&i| i as usize >= MAX_READ_FIELDS)
        {
            bail!(
                "FORMAT field: GT, DP, GQ, AD and RNC must be among the first {} fields",
                MAX_READ_FIELDS
            );
        }

        let mut parser = Self {
            read_fields: 0,
            gt_idx,
            dp_idx,
            gq_idx,
            ad_idx,
            rnc_idx,
            parse_rnc: false,
            field_count: idx,
            has_ad: ad_idx.is_some(),
        };
        parser.set_read_fields();
        Ok(parser)
    }

    fn set_read_fields(&mut self) {
        let rnc = if self.parse_rnc { self.rnc_idx } else { None };
        self.read_fields = [self.gt_idx, self.dp_idx, self.gq_idx, self.ad_idx, rnc]
            .iter()
            .flatten()
            .map(|&i| i as usize + 1)
            .max()
            .unwrap_or(0);
    }

    /// Enable or disable reading of the RNC field in `parse_sample_into`.
    pub fn with_rnc(mut self, enabled: bool) -> Self {
        self.parse_rnc = enabled;
        self.set_read_fields();
        self
    }

    /// True when RNC parsing is enabled and the FORMAT contains RNC.
    pub fn has_rnc(&self) -> bool {
        self.parse_rnc && self.rnc_idx.is_some()
    }

    /// Parse a single sample's FORMAT data.
    /// Sample data looks like: "0/1:45:99:10,35" (matching FORMAT "GT:DP:GQ:AD")
    #[cfg(test)]
    pub fn parse_sample(&self, sample: &[u8], num_alleles: usize) -> SampleData {
        let mut data = SampleData::default();

        // Fast path: empty or missing sample
        if sample.is_empty() || sample == b"." {
            data.gt = (-1, -1);
            return data;
        }

        // Find field boundaries
        let mut field_starts = [0usize; 16]; // Support up to 16 FORMAT fields
        let mut field_ends = [0usize; 16];
        let mut field_idx = 0usize;

        let mut pos = 0;
        while pos < sample.len() && field_idx < self.field_count as usize {
            field_starts[field_idx] = pos;

            match find_colon(&sample[pos..]) {
                Some(colon_pos) => {
                    field_ends[field_idx] = pos + colon_pos;
                    pos += colon_pos + 1;
                }
                None => {
                    field_ends[field_idx] = sample.len();
                    pos = sample.len();
                }
            }
            field_idx += 1;
        }

        // Parse GT (required)
        if let Some(gt_idx) = self.gt_idx {
            let idx = gt_idx as usize;
            if idx < field_idx {
                let gt_field = &sample[field_starts[idx]..field_ends[idx]];
                data.gt = parse_gt_fast(gt_field);
                data.phased = gt_field.contains(&b'|');
            }
        }

        // Parse DP
        if let Some(dp_idx) = self.dp_idx {
            let idx = dp_idx as usize;
            if idx < field_idx {
                let dp_field = &sample[field_starts[idx]..field_ends[idx]];
                data.dp = parse_int_fast(dp_field);
            }
        }

        // Parse GQ
        if let Some(gq_idx) = self.gq_idx {
            let idx = gq_idx as usize;
            if idx < field_idx {
                let gq_field = &sample[field_starts[idx]..field_ends[idx]];
                data.gq = parse_int_fast(gq_field);
            }
        }

        // Parse AD (optional, comma-separated)
        if let Some(ad_idx) = self.ad_idx {
            let idx = ad_idx as usize;
            if idx < field_idx {
                let ad_field = &sample[field_starts[idx]..field_ends[idx]];
                data.ad = Some(parse_ad(ad_field, num_alleles));
            }
        }

        data
    }

    /// Parse a single sample's FORMAT data, appending AD directly to output buffer.
    /// This avoids per-sample allocation for AD values. The flash readers used it up to
    /// v0.4.1; it is kept as the test reference for `parse_samples`.
    #[cfg(test)]
    pub fn parse_sample_into(
        &self,
        sample: &[u8],
        num_alleles: usize,
        ad_out: Option<&mut Vec<i32>>,
    ) -> SampleDataNoAd {
        let mut data = SampleDataNoAd::default();

        // Fast path: empty or missing sample
        if sample.is_empty() || sample == b"." {
            data.gt = (-1, -1);
            // Pad AD output with zeros if needed
            if let Some(ad) = ad_out {
                ad.extend(std::iter::repeat(0).take(num_alleles));
            }
            return data;
        }

        // Find field boundaries
        let mut field_starts = [0usize; 16];
        let mut field_ends = [0usize; 16];
        let mut field_idx = 0usize;

        let mut pos = 0;
        while pos < sample.len() && field_idx < self.field_count as usize {
            field_starts[field_idx] = pos;

            match find_colon(&sample[pos..]) {
                Some(colon_pos) => {
                    field_ends[field_idx] = pos + colon_pos;
                    pos += colon_pos + 1;
                }
                None => {
                    field_ends[field_idx] = sample.len();
                    pos = sample.len();
                }
            }
            field_idx += 1;
        }

        // Parse GT (required)
        if let Some(gt_idx) = self.gt_idx {
            let idx = gt_idx as usize;
            if idx < field_idx {
                let gt_field = &sample[field_starts[idx]..field_ends[idx]];
                data.gt = parse_gt_fast(gt_field);
                data.phased = gt_field.contains(&b'|');
            }
        }

        // Parse DP
        if let Some(dp_idx) = self.dp_idx {
            let idx = dp_idx as usize;
            if idx < field_idx {
                let dp_field = &sample[field_starts[idx]..field_ends[idx]];
                data.dp = parse_int_fast(dp_field);
            }
        }

        // Parse GQ
        if let Some(gq_idx) = self.gq_idx {
            let idx = gq_idx as usize;
            if idx < field_idx {
                let gq_field = &sample[field_starts[idx]..field_ends[idx]];
                data.gq = parse_int_fast(gq_field);
            }
        }

        // Parse RNC from the field boundaries already found (no extra pass)
        if self.parse_rnc {
            if let Some(rnc_idx) = self.rnc_idx {
                let idx = rnc_idx as usize;
                if idx < field_idx {
                    data.rnc_empty = parse_rnc_empty(&sample[field_starts[idx]..field_ends[idx]]);
                }
            }
        }

        // Parse AD directly into output buffer (no allocation)
        if let Some(ad) = ad_out {
            if let Some(ad_idx) = self.ad_idx {
                let idx = ad_idx as usize;
                if idx < field_idx {
                    let ad_field = &sample[field_starts[idx]..field_ends[idx]];
                    parse_ad_into(ad_field, num_alleles, ad);
                } else {
                    // AD field not present for this sample, pad with zeros
                    ad.extend(std::iter::repeat(0).take(num_alleles));
                }
            } else {
                // AD not in FORMAT, pad with zeros
                ad.extend(std::iter::repeat(0).take(num_alleles));
            }
        }

        data
    }

    /// Check if this FORMAT has AD field
    #[cfg(test)]
    pub fn has_ad(&self) -> bool {
        self.has_ad
    }

    /// Parse the samples data of one record (everything after the FORMAT field's tab) in one
    /// pass over its bytes.
    ///
    /// The values are those of splitting the data at tabs and parsing each cell on its own
    /// (`parse_sample_into`): an empty or `.` cell is missing (GT -1/-1, DP and GQ 0, AD 0s,
    /// RNC 0); otherwise the cell's first `field_count` `:`-separated fields are read, a
    /// trailing `:` adds no empty field, and a field the cell lacks keeps its default
    /// (GT 0/0, DP, GQ and RNC 0, AD 0s). A trailing tab adds no cell.
    ///
    /// `include` marks the samples to parse by index (`None` = all); samples past its end are
    /// skipped. `capacity` is the expected number of included samples, for preallocation.
    pub fn parse_samples(
        &self,
        data: &[u8],
        num_alleles: usize,
        include: Option<&[bool]>,
        with_offsets: bool,
        capacity: usize,
    ) -> SampleColumns {
        let mut cols = SampleColumns {
            gt: Vec::with_capacity(capacity * 2),
            dp: Vec::with_capacity(capacity),
            gq: Vec::with_capacity(capacity),
            ad: self.has_ad.then(|| Vec::with_capacity(capacity * num_alleles)),
            rnc_empty: self.parse_rnc.then(|| Vec::with_capacity(capacity)),
            offsets: with_offsets.then(|| Vec::with_capacity(capacity + 1)),
        };
        let mut seps = Separators::new(data);
        let mut start = 0usize;
        let mut idx = 0usize;
        while start < data.len() {
            if let Some(offsets) = cols.offsets.as_mut() {
                offsets.push(start as u32);
            }
            let included = include.is_none_or(|m| m.get(idx).copied().unwrap_or(false));
            let end = if included {
                self.parse_cell(data, start, &mut seps, num_alleles, &mut cols)
            } else {
                seps.next_tab()
            };
            idx += 1;
            start = end + 1;
        }
        if let Some(offsets) = cols.offsets.as_mut() {
            offsets.push(start.saturating_sub(1) as u32);
        }
        cols
    }

    /// Parse the cell starting at `data[start]`, appending its values to `cols`. `seps` must
    /// be at the cell's first separator. Returns the index of the tab that ends the cell, or
    /// `data.len()`, with `seps` past it.
    #[inline(always)]
    fn parse_cell(
        &self,
        data: &[u8],
        start: usize,
        seps: &mut Separators,
        num_alleles: usize,
        cols: &mut SampleColumns,
    ) -> usize {
        // ends[k] = end of field k; field k starts at `start` (k = 0) or ends[k - 1] + 1
        let mut ends = [0usize; MAX_READ_FIELDS];
        let (e0, tab0) = seps.next();
        if tab0 && (e0 == start || (e0 == start + 1 && data[start] == b'.')) {
            // Empty or `.` cell
            cols.gt.push(-1);
            cols.gt.push(-1);
            cols.dp.push(0);
            cols.gq.push(0);
            if let Some(r) = cols.rnc_empty.as_mut() {
                r.push(0);
            }
            if let Some(ad) = cols.ad.as_mut() {
                ad.extend(std::iter::repeat_n(0, num_alleles));
            }
            return e0;
        }
        ends[0] = e0;
        let mut nf = 1usize;
        let end = if tab0 {
            e0
        } else {
            loop {
                if nf == self.read_fields {
                    // The fields after the last one read do not matter
                    break seps.next_tab();
                }
                let (e, tab) = seps.next();
                if tab && e == ends[nf - 1] + 1 {
                    // A trailing `:` adds no empty field
                    break e;
                }
                ends[nf] = e;
                nf += 1;
                if tab {
                    break e;
                }
            }
        };

        let field = |idx: Option<u8>| -> Option<&[u8]> {
            let k = idx? as usize;
            if k >= nf {
                return None;
            }
            let from = if k == 0 { start } else { ends[k - 1] + 1 };
            Some(&data[from..ends[k]])
        };
        let gt = field(self.gt_idx).map_or((0, 0), parse_gt_fast);
        cols.gt.push(gt.0);
        cols.gt.push(gt.1);
        cols.dp.push(field(self.dp_idx).map_or(0, parse_int_fast));
        cols.gq.push(field(self.gq_idx).map_or(0, parse_int_fast));
        if let Some(r) = cols.rnc_empty.as_mut() {
            r.push(field(self.rnc_idx).map_or(0, parse_rnc_empty));
        }
        if let Some(ad) = cols.ad.as_mut() {
            match field(self.ad_idx) {
                Some(value) => parse_ad_into(value, num_alleles, ad),
                None => ad.extend(std::iter::repeat_n(0, num_alleles)),
            }
        }
        end
    }
}

/// The `:` and tab positions of a record's samples data, found 64 bytes at a time and
/// returned in order.
struct Separators<'a> {
    data: &'a [u8],
    /// Start of the current 64-byte block
    base: usize,
    /// `:` or tab bits of the block not yet returned
    any: u64,
    /// Tab bits of the block
    tab: u64,
}

impl<'a> Separators<'a> {
    fn new(data: &'a [u8]) -> Self {
        let (any, tab) = block_masks(data, 0);
        Self { data, base: 0, any, tab }
    }

    /// The next separator: its index and whether it ends a cell (a tab). At the end of the
    /// data, `(data.len(), true)`.
    #[inline(always)]
    fn next(&mut self) -> (usize, bool) {
        loop {
            if self.any != 0 {
                let i = self.any.trailing_zeros();
                self.any &= self.any - 1;
                return (self.base + i as usize, (self.tab >> i) & 1 != 0);
            }
            if !self.advance() {
                return (self.data.len(), true);
            }
        }
    }

    /// Skip past the next tab; returns its index, or `data.len()` if there is none.
    #[inline(always)]
    fn next_tab(&mut self) -> usize {
        loop {
            let tabs = self.any & self.tab;
            if tabs != 0 {
                let i = tabs.trailing_zeros();
                self.any &= !(u64::MAX >> (63 - i));
                return self.base + i as usize;
            }
            if !self.advance() {
                return self.data.len();
            }
        }
    }

    /// Load the next block; false at the end of the data.
    #[inline(always)]
    fn advance(&mut self) -> bool {
        if self.base + 64 >= self.data.len() {
            self.any = 0;
            return false;
        }
        self.base += 64;
        (self.any, self.tab) = block_masks(self.data, self.base);
        true
    }
}

/// Bitmaps of the `:`-or-tab bytes and of the tab bytes in `data[base..base + 64]` (bytes
/// past the end count as neither).
#[inline(always)]
fn block_masks(data: &[u8], base: usize) -> (u64, u64) {
    match data.get(base..base + 64) {
        Some(full) => masks_64(full.try_into().unwrap()),
        None => {
            let mut block = [0u8; 64];
            let tail = &data[base.min(data.len())..];
            block[..tail.len()].copy_from_slice(tail);
            masks_64(&block)
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn masks_64(block: &[u8; 64]) -> (u64, u64) {
    use std::arch::x86_64::*;
    // SAFETY: SSE2 is part of the x86_64 baseline, and each unaligned load reads 16 of the
    // 64 bytes of `block`.
    unsafe {
        let colon = _mm_set1_epi8(b':' as i8);
        let tab = _mm_set1_epi8(b'\t' as i8);
        let (mut any, mut tabs) = (0u64, 0u64);
        for k in 0..4 {
            let v = _mm_loadu_si128(block.as_ptr().add(16 * k) as *const __m128i);
            let t = _mm_cmpeq_epi8(v, tab);
            let a = _mm_or_si128(t, _mm_cmpeq_epi8(v, colon));
            tabs |= (_mm_movemask_epi8(t) as u32 as u64) << (16 * k);
            any |= (_mm_movemask_epi8(a) as u32 as u64) << (16 * k);
        }
        (any, tabs)
    }
}

#[cfg(not(target_arch = "x86_64"))]
#[inline(always)]
fn masks_64(block: &[u8; 64]) -> (u64, u64) {
    let (mut any, mut tabs) = (0u64, 0u64);
    for (i, &b) in block.iter().enumerate() {
        let t = (b == b'\t') as u64;
        tabs |= t << i;
        any |= (t | (b == b':') as u64) << i;
    }
    (any, tabs)
}

/// Parsed sample data without AD (AD is written directly to output buffer)
#[cfg(test)]
#[derive(Debug, Clone, Default)]
pub struct SampleDataNoAd {
    /// Genotype alleles (-1 = missing, 0 = ref, 1+ = alt)
    pub gt: (i8, i8),
    /// Is genotype phased?
    pub phased: bool,
    /// Read depth (DP)
    pub dp: i32,
    /// Genotype quality (GQ)
    pub gq: i32,
    /// Bitmask of haplotypes with an empty RNC (`RNC_HAP1_EMPTY` | `RNC_HAP2_EMPTY`);
    /// 0 unless RNC parsing is enabled and the field is present
    pub rnc_empty: u8,
}

/// Fast genotype parsing with common pattern fast-path.
/// Returns (allele1, allele2) where -1 = missing, 0 = ref, 1+ = alt.
#[inline(always)]
pub fn parse_gt_fast(gt: &[u8]) -> (i8, i8) {
    // Fast path: handle the most common genotypes directly
    // This avoids parsing for 99%+ of genotypes
    // IMPORTANT: Only match when gt is EXACTLY 3 chars to avoid matching prefixes
    // e.g., "0/10" should NOT match "0/1"
    if gt.len() == 3 {
        match gt {
            b"0/0" | b"0|0" => return (0, 0),
            b"0/1" | b"0|1" => return (0, 1),
            b"1/0" | b"1|0" => return (1, 0),
            b"1/1" | b"1|1" => return (1, 1),
            b"./." | b".|." => return (-1, -1),
            b"0/2" | b"0|2" => return (0, 2),
            b"2/0" | b"2|0" => return (2, 0),
            b"1/2" | b"1|2" => return (1, 2),
            b"2/1" | b"2|1" => return (2, 1),
            b"2/2" | b"2|2" => return (2, 2),
            _ => {}
        }
    }

    // Handle haploid genotypes
    if gt.len() == 1 {
        return match gt[0] {
            b'0' => (0, -1),
            b'1' => (1, -1),
            b'.' => (-1, -1),
            _ => parse_gt_general(gt),
        };
    }

    // Slow path for unusual genotypes (multiallelic > 2, higher ploidy, etc.)
    parse_gt_general(gt)
}

/// General genotype parsing for unusual cases.
fn parse_gt_general(gt: &[u8]) -> (i8, i8) {
    let mut alleles = (-1i8, -1i8);
    let mut pos = 0;
    let mut allele_idx = 0;

    while pos < gt.len() && allele_idx < 2 {
        // Find end of current allele (separator or end)
        let end = gt[pos..]
            .iter()
            .position(|&b| b == b'/' || b == b'|')
            .map(|p| pos + p)
            .unwrap_or(gt.len());

        let allele_bytes = &gt[pos..end];

        let allele = if allele_bytes == b"." {
            -1
        } else {
            atoi_simd::parse::<i8>(allele_bytes).unwrap_or(-1)
        };

        if allele_idx == 0 {
            alleles.0 = allele;
        } else {
            alleles.1 = allele;
        }

        allele_idx += 1;
        pos = end + 1;
    }

    alleles
}

/// Fast integer parsing with missing value handling.
/// Optimized for small integers (1-2 digits) which are >99% of DP/GQ/AD values.
#[inline(always)]
fn parse_int_fast(bytes: &[u8]) -> i32 {
    match bytes.len() {
        0 => 0,
        1 => {
            let b = bytes[0];
            if b == b'.' {
                0
            } else {
                (b.wrapping_sub(b'0')) as i32
            }
        }
        2 => {
            let b0 = bytes[0];
            let b1 = bytes[1];
            // Fast path for 2-digit numbers (10-99)
            ((b0.wrapping_sub(b'0')) as i32 * 10) + (b1.wrapping_sub(b'0')) as i32
        }
        _ => {
            // Fallback for 3+ digits or special values
            if bytes == b"." {
                0
            } else {
                atoi_simd::parse::<i32>(bytes).unwrap_or(0)
            }
        }
    }
}

/// Parse AD field (comma-separated integers).
/// Optimized for biallelic variants (91.7% of cases) with small values.
#[cfg(test)]
#[inline(always)]
fn parse_ad(ad: &[u8], num_alleles: usize) -> Vec<i32> {
    if ad.is_empty() || ad == b"." {
        return vec![0; num_alleles];
    }

    // Fast path for biallelic (2 alleles) - 91.7% of cases
    // Common patterns: "36,0", "0,25", "15,20"
    if num_alleles == 2 {
        // Find comma position with simple scan (faster than memchr for short strings)
        if let Some(comma_pos) = find_comma_short(ad) {
            let ref_depth = parse_int_fast(&ad[..comma_pos]);
            let alt_depth = parse_int_fast(&ad[comma_pos + 1..]);
            return vec![ref_depth, alt_depth];
        }
        // No comma found - single value, pad with 0
        return vec![parse_int_fast(ad), 0];
    }

    // General path for multi-allelic variants
    let mut values = Vec::with_capacity(num_alleles);
    let mut pos = 0;

    while pos < ad.len() {
        // Find next comma
        let end = match find_comma_short(&ad[pos..]) {
            Some(comma_pos) => pos + comma_pos,
            None => ad.len(),
        };

        values.push(parse_int_fast(&ad[pos..end]));
        pos = end + 1;
    }

    // Pad with zeros if needed
    while values.len() < num_alleles {
        values.push(0);
    }

    values
}

/// Parse AD field directly into output buffer (no allocation).
/// Optimized for biallelic variants (91.7% of cases) with small values.
#[inline(always)]
fn parse_ad_into(ad: &[u8], num_alleles: usize, out: &mut Vec<i32>) {
    if ad.is_empty() || ad == b"." {
        out.extend(std::iter::repeat(0).take(num_alleles));
        return;
    }

    // Fast path for biallelic (2 alleles) - 91.7% of cases
    if num_alleles == 2 {
        if let Some(comma_pos) = find_comma_short(ad) {
            out.push(parse_int_fast(&ad[..comma_pos]));
            out.push(parse_int_fast(&ad[comma_pos + 1..]));
        } else {
            out.push(parse_int_fast(ad));
            out.push(0);
        }
        return;
    }

    // General path for multi-allelic variants
    let mut pos = 0;
    let mut count = 0;

    while pos < ad.len() {
        let end = match find_comma_short(&ad[pos..]) {
            Some(comma_pos) => pos + comma_pos,
            None => ad.len(),
        };

        out.push(parse_int_fast(&ad[pos..end]));
        count += 1;
        pos = end + 1;
    }

    // Pad with zeros if needed
    while count < num_alleles {
        out.push(0);
        count += 1;
    }
}

/// Find comma in short byte slice. For AD values (typically <10 bytes),
/// a simple loop is faster than SIMD memchr due to setup overhead.
#[inline(always)]
fn find_comma_short(data: &[u8]) -> Option<usize> {
    // Unrolled loop for common cases (values up to 3 digits each = 7 bytes max for biallelic)
    let len = data.len();
    if len >= 1 && data[0] == b',' { return Some(0); }
    if len >= 2 && data[1] == b',' { return Some(1); }
    if len >= 3 && data[2] == b',' { return Some(2); }
    if len >= 4 && data[3] == b',' { return Some(3); }
    if len >= 5 && data[4] == b',' { return Some(4); }
    if len >= 6 && data[5] == b',' { return Some(5); }
    if len >= 7 && data[6] == b',' { return Some(6); }
    // Fallback for longer values
    if len > 7 {
        for i in 7..len {
            if data[i] == b',' {
                return Some(i);
            }
        }
    }
    None
}

/// Find colon in byte slice. For sample fields (GT:DP:GQ:AD values typically <20 bytes),
/// a simple loop avoids LazyLock overhead and is competitive with SIMD for short strings.
#[inline(always)]
fn find_colon(data: &[u8]) -> Option<usize> {
    // Unrolled loop for common field lengths
    let len = data.len();
    if len >= 1 && data[0] == b':' { return Some(0); }
    if len >= 2 && data[1] == b':' { return Some(1); }
    if len >= 3 && data[2] == b':' { return Some(2); }
    if len >= 4 && data[3] == b':' { return Some(3); }
    if len >= 5 && data[4] == b':' { return Some(4); }
    if len >= 6 && data[5] == b':' { return Some(5); }
    if len >= 7 && data[6] == b':' { return Some(6); }
    if len >= 8 && data[7] == b':' { return Some(7); }
    // Fallback for longer values
    if len > 8 {
        for i in 8..len {
            if data[i] == b':' {
                return Some(i);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rnc_empty_bits() {
        assert_eq!(parse_rnc_empty(b".,."), RNC_HAP1_EMPTY | RNC_HAP2_EMPTY);
        assert_eq!(parse_rnc_empty(b"1,."), RNC_HAP2_EMPTY);
        assert_eq!(parse_rnc_empty(b".,1"), RNC_HAP1_EMPTY);
        assert_eq!(parse_rnc_empty(b"1,1"), 0);
        assert_eq!(parse_rnc_empty(b"."), 0b11);
        assert_eq!(parse_rnc_empty(b"D,."), 0b10);
    }

    #[test]
    fn parse_sample_into_reads_rnc_when_enabled() {
        let p = FormatParser::new(b"GT:DP:AD:SB:GQ:PL:RNC")
            .unwrap()
            .with_rnc(true);
        assert!(p.has_rnc());
        assert_eq!(
            p.parse_sample_into(b"./.:3:1,2:0,0,0,0:5:0,0,0:.,.", 2, None).rnc_empty,
            0b11
        );
        assert_eq!(
            p.parse_sample_into(b"./.:0:0,0:0,0,0,0:0:0,0,0:1,1", 2, None).rnc_empty,
            0
        );
        assert_eq!(p.parse_sample_into(b".", 2, None).rnc_empty, 0);
    }

    #[test]
    fn rnc_ignored_when_disabled() {
        let p = FormatParser::new(b"GT:DP:AD:SB:GQ:PL:RNC").unwrap();
        assert!(!p.has_rnc());
        assert_eq!(
            p.parse_sample_into(b"./.:3:1,2:0,0,0,0:5:0,0,0:.,.", 2, None).rnc_empty,
            0
        );
    }

    #[test]
    fn has_rnc_false_when_format_lacks_rnc() {
        let p = FormatParser::new(b"GT:DP:GQ").unwrap().with_rnc(true);
        assert!(!p.has_rnc());
    }

    #[test]
    fn test_format_parser_new() {
        let parser = FormatParser::new(b"GT:DP:GQ:AD").unwrap();
        assert_eq!(parser.gt_idx, Some(0));
        assert_eq!(parser.dp_idx, Some(1));
        assert_eq!(parser.gq_idx, Some(2));
        assert_eq!(parser.ad_idx, Some(3));
        assert_eq!(parser.field_count, 4);
    }

    #[test]
    fn test_parse_sample() {
        let parser = FormatParser::new(b"GT:DP:GQ:AD").unwrap();
        let data = parser.parse_sample(b"0/1:45:99:10,35", 2);

        assert_eq!(data.gt, (0, 1));
        assert!(!data.phased);
        assert_eq!(data.dp, 45);
        assert_eq!(data.gq, 99);
        assert_eq!(data.ad, Some(vec![10, 35]));
    }

    #[test]
    fn test_parse_gt_fast() {
        assert_eq!(parse_gt_fast(b"0/0"), (0, 0));
        assert_eq!(parse_gt_fast(b"0/1"), (0, 1));
        assert_eq!(parse_gt_fast(b"1/1"), (1, 1));
        assert_eq!(parse_gt_fast(b"./."), (-1, -1));
        assert_eq!(parse_gt_fast(b"0|1"), (0, 1));
        assert_eq!(parse_gt_fast(b"1|0"), (1, 0));
    }

    #[test]
    fn test_parse_gt_multiallelic() {
        assert_eq!(parse_gt_fast(b"0/2"), (0, 2));
        assert_eq!(parse_gt_fast(b"1/2"), (1, 2));
        assert_eq!(parse_gt_fast(b"2/2"), (2, 2));
        assert_eq!(parse_gt_fast(b"0/3"), (0, 3)); // Uses slow path
    }

    #[test]
    fn test_parse_gt_double_digit_alleles() {
        // CRITICAL: These must NOT match the fast-path prefixes
        // e.g., "0/10" should NOT be parsed as (0, 1) by matching "0/1" prefix
        assert_eq!(parse_gt_fast(b"0/10"), (0, 10));
        assert_eq!(parse_gt_fast(b"0/15"), (0, 15));
        assert_eq!(parse_gt_fast(b"1/10"), (1, 10));
        assert_eq!(parse_gt_fast(b"10/10"), (10, 10));
        assert_eq!(parse_gt_fast(b"10/20"), (10, 20));
        assert_eq!(parse_gt_fast(b"1/31"), (1, 31)); // Max common multiallelic
        // Phased variants
        assert_eq!(parse_gt_fast(b"0|10"), (0, 10));
        assert_eq!(parse_gt_fast(b"10|0"), (10, 0));
    }

    #[test]
    fn test_parse_haploid() {
        assert_eq!(parse_gt_fast(b"0"), (0, -1));
        assert_eq!(parse_gt_fast(b"1"), (1, -1));
        assert_eq!(parse_gt_fast(b"."), (-1, -1));
    }

    // ---- parse_samples: one pass over a record's samples ----

    const MASKED_FORMAT: &[u8] = b"GT:DP:AD:SB:GQ:PL:RNC";

    /// The per-sample loop of the flash readers up to v0.4.1: split the samples data with
    /// `VcfLine::samples`, parse each included cell with `parse_sample_into`.
    fn per_sample_reference(
        p: &FormatParser,
        data: &[u8],
        num_alleles: usize,
        include: Option<&[bool]>,
        with_offsets: bool,
    ) -> SampleColumns {
        let mut line = b"c\t1\t.\tA\tC\t.\t.\t.\tGT\t".to_vec();
        line.extend_from_slice(data);
        let vcf_line = super::super::parser::VcfLine::parse(&line).unwrap();
        let mut cols = SampleColumns {
            ad: p.has_ad().then(Vec::new),
            rnc_empty: p.parse_rnc.then(Vec::new),
            offsets: with_offsets.then(Vec::new),
            ..Default::default()
        };
        let mut offset = 0u32;
        for (idx, cell) in vcf_line.samples().enumerate() {
            if let Some(o) = cols.offsets.as_mut() {
                o.push(offset);
            }
            if include.is_none_or(|m| m.get(idx).copied().unwrap_or(false)) {
                let s = p.parse_sample_into(cell, num_alleles, cols.ad.as_mut());
                cols.gt.push(s.gt.0);
                cols.gt.push(s.gt.1);
                cols.dp.push(s.dp);
                cols.gq.push(s.gq);
                if let Some(r) = cols.rnc_empty.as_mut() {
                    r.push(s.rnc_empty);
                }
            }
            offset += cell.len() as u32 + 1;
        }
        if let Some(o) = cols.offsets.as_mut() {
            o.push(offset.saturating_sub(1));
        }
        cols
    }

    #[test]
    fn parse_samples_reads_every_field_of_masked_export_cells() {
        let p = FormatParser::new(MASKED_FORMAT).unwrap().with_rnc(true);
        let data = b"./.:15:15,0:.,.,.,.:46:.:.,.\t0/1:42:25,17:9,16,11,6:99:265,0,449:1,1\t.";
        let cols = p.parse_samples(data, 2, None, false, 0);
        assert_eq!(cols.gt, vec![-1, -1, 0, 1, -1, -1]);
        assert_eq!(cols.dp, vec![15, 42, 0]);
        assert_eq!(cols.gq, vec![46, 99, 0]);
        assert_eq!(cols.ad, Some(vec![15, 0, 25, 17, 0, 0]));
        assert_eq!(cols.rnc_empty, Some(vec![0b11, 0, 0]));
        assert_eq!(cols.offsets, None);
    }

    #[test]
    fn parse_samples_parses_only_included_samples() {
        let p = FormatParser::new(b"GT:DP:GQ").unwrap();
        let data = b"0/0:10:20\t0/1:11:21\t1/1:12:22";
        let cols = p.parse_samples(data, 2, Some(&[true, false, true]), false, 0);
        assert_eq!(cols.gt, vec![0, 0, 1, 1]);
        assert_eq!(cols.dp, vec![10, 12]);
        assert_eq!(cols.gq, vec![20, 22]);
        assert_eq!(cols.ad, None);
        assert_eq!(cols.rnc_empty, None);
    }

    #[test]
    fn parse_samples_offsets_mark_every_sample_start_and_the_end() {
        let p = FormatParser::new(b"GT").unwrap();
        let cols = p.parse_samples(b"0/0\t0/1\t1/1", 2, None, true, 0);
        assert_eq!(cols.offsets, Some(vec![0, 4, 8, 11]));
    }

    /// Synthetic samples data shaped like a masked cohort export (FORMAT `GT:DP:AD:SB:GQ:PL:RNC`, about 77% `./.`,
    /// 22% `0/0`, 1% `0/1` cells).
    fn masked_export_samples(n: usize) -> Vec<u8> {
        let mut data = Vec::with_capacity(n * 30);
        let mut x = 0x2545_f491_4f6c_dd1du64;
        for i in 0..n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let dp = 5 + x % 60;
            let gq = x % 100;
            if i > 0 {
                data.push(b'\t');
            }
            let cell = match x % 100 {
                0 => format!("0/1:{dp}:{},{}:3,4,5,6:{gq}:120,0,300:.,.", dp / 2, dp - dp / 2),
                1..=22 => format!("0/0:{dp}:{dp},0:.,.,.,.:{gq}:.:.,."),
                _ => format!("./.:{dp}:{dp},0:.,.,.,.:{gq}:.:.,."),
            };
            data.extend_from_slice(cell.as_bytes());
        }
        data
    }

    /// Times the per-sample loop and parse_samples on one 75k-sample record.
    /// Run: cargo test --release --bin gcad_vcf_qc_rust bench_parse_samples -- --ignored --nocapture
    /// (with BENCH_ONLY_NEW=1 only parse_samples runs, e.g. to count its instructions with perf stat)
    #[test]
    #[ignore]
    fn bench_parse_samples() {
        let n = 75_000;
        let data = masked_export_samples(n);
        let p = FormatParser::new(MASKED_FORMAT).unwrap().with_rnc(true);
        let mut line = b"c\t1\t.\tA\tC\t.\t.\t.\tGT\t".to_vec();
        line.extend_from_slice(&data);
        let vcf_line = super::super::parser::VcfLine::parse(&line).unwrap();
        let rounds = 40;
        for _ in 0..2 {
            let t = std::time::Instant::now();
            let mut sum = 0i64;
            let old_rounds = if std::env::var_os("BENCH_ONLY_NEW").is_some() { 0 } else { rounds };
            for _ in 0..old_rounds {
                let mut gt = Vec::with_capacity(n * 2);
                let mut dp = Vec::with_capacity(n);
                let mut gq = Vec::with_capacity(n);
                let mut rnc = Vec::with_capacity(n);
                let mut ad = Vec::with_capacity(n * 2);
                for cell in vcf_line.samples() {
                    let s = p.parse_sample_into(cell, 2, Some(&mut ad));
                    gt.push(s.gt.0);
                    gt.push(s.gt.1);
                    dp.push(s.dp);
                    gq.push(s.gq);
                    rnc.push(s.rnc_empty);
                }
                sum += dp.iter().map(|&v| v as i64).sum::<i64>() + gt.len() as i64 + gq.len() as i64 + ad.len() as i64 + rnc.len() as i64;
            }
            let old = t.elapsed().as_nanos() as f64 / (rounds * n) as f64;
            let t = std::time::Instant::now();
            for _ in 0..rounds {
                let cols = p.parse_samples(&data, 2, None, false, n);
                sum += cols.dp.iter().map(|&v| v as i64).sum::<i64>() + cols.gt.len() as i64;
            }
            let new = t.elapsed().as_nanos() as f64 / (rounds * n) as f64;
            println!("per-sample loop {old:.2} ns/sample, parse_samples {new:.2} ns/sample, {:.2}x (checksum {sum})", old / new);
        }
    }

    mod parse_samples_props {
        use super::*;
        use proptest::prelude::*;

        /// GT plus up to 7 other names (repeats and unknown names included), in any order.
        fn format_strategy() -> impl Strategy<Value = Vec<u8>> {
            let names = vec!["GT", "DP", "AD", "SB", "GQ", "PL", "RNC", "XX"];
            (
                prop::collection::vec(prop::sample::select(names), 0..8),
                any::<prop::sample::Index>(),
            )
                .prop_map(|(mut names, at)| {
                    names.insert(at.index(names.len() + 1), "GT");
                    names.join(":").into_bytes()
                })
        }

        /// Any mix of the bytes that occur in sample cells, plus two that should not.
        fn raw_samples() -> impl Strategy<Value = Vec<u8>> {
            prop::collection::vec(prop::sample::select(b"0123456789./|,:\t-A".to_vec()), 0..160)
        }

        /// Cells built from realistic and odd field values, 0-9 fields each.
        fn structured_samples() -> impl Strategy<Value = Vec<u8>> {
            let values = vec![
                "0/0", "./.", "0/1", "1/1", "./0", "0|1", "10/10", "1/31", "0", ".", "", "12",
                "250", "15,0", "25,17", "1,2,3", ".,.", "1,1", "D,.", ".,.,.,.", "9,16,11,6",
                "265,0,449", "-1", "A",
            ];
            let cell = prop::collection::vec(prop::sample::select(values), 0..10)
                .prop_map(|fields| fields.join(":"));
            (prop::collection::vec(cell, 0..12), any::<bool>()).prop_map(|(cells, trailing_tab)| {
                let mut data = cells.join("\t");
                if trailing_tab {
                    data.push('\t');
                }
                data.into_bytes()
            })
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(4000))]

            /// parse_samples gives exactly what the per-sample loop gave, for any input.
            #[test]
            fn parse_samples_matches_per_sample_parsing(
                format in format_strategy(),
                data in prop_oneof![raw_samples(), structured_samples()],
                num_alleles in 1usize..=4,
                rnc in any::<bool>(),
                mask in prop::option::of(prop::collection::vec(any::<bool>(), 0..14)),
                with_offsets in any::<bool>(),
            ) {
                let p = FormatParser::new(&format).unwrap().with_rnc(rnc);
                let got = p.parse_samples(&data, num_alleles, mask.as_deref(), with_offsets, 0);
                let want = per_sample_reference(&p, &data, num_alleles, mask.as_deref(), with_offsets);
                prop_assert_eq!(got, want);
            }
        }
    }
}
