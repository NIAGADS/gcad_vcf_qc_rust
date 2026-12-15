//! Quality control logic for variant processing.
//!
//! This module contains the core QC functionality for analyzing VCF variants:
//! - `process_variant`: Main function to process a VCF record and apply QC filters
//! - `classify_variant_type`: Classify variants as SNV, Insertion, Deletion, MULTI_SNP, etc.
//! - `check_monomorphic`: Detect monomorphic variants with special handling for multiallelic sites
//! - `calculate_recommended_drop`: Combined QC metrics to flag low-quality variants
//!
//! This module applies DP/GQ thresholds, calculates genotype statistics, and determines
//! which genotypes should be masked in the filtered output.

use anyhow::{Context, Result};
use rust_htslib::bcf::{self, Read};
use crate::types::{GenotypeStats, QcThresholds, VariantRecord, SampleStats, ChromosomeCache};
use crate::variant_reader::UnifiedVariant;

#[cfg(test)]
mod reference;

/// How males are counted on chrX
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChrXMode {
    /// Diploid everywhere (neither flag)
    Off,
    /// Hemizygous on all of chrX (`--chrx`)
    Hemizygous,
    /// Hemizygous on chrX outside the pseudoautosomal regions, diploid in them (`--par-aware`)
    ParAware,
}

/// GRCh38 pseudoautosomal regions PAR1 and PAR2 on chrX (1-based, inclusive). Their sequence is on
/// chrY too, so a male has two copies there.
const CHRX_PARS: [(u32, u32); 2] = [(10_001, 2_781_479), (155_701_383, 156_030_895)];
/// Length of chrX in GRCh38, the build `CHRX_PARS` is for
pub const GRCH38_CHRX_LENGTH: u64 = 156_040_895;

/// Context for chrX hemizygosity mode processing
/// Contains sex information for each sample to detect invalid male heterozygous calls
#[derive(Debug, Clone)]
pub struct ChrXContext {
    /// Sex per sample index: 0=male, 1=female
    pub sample_sex: Vec<u8>,
    /// Males are diploid in the pseudoautosomal regions
    par_aware: bool,
}

impl ChrXContext {
    /// Males hemizygous on all of chrX
    pub fn new(sample_sex: Vec<u8>) -> Self {
        Self { sample_sex, par_aware: false }
    }

    /// Males hemizygous on chrX outside the pseudoautosomal regions
    pub fn par_aware(sample_sex: Vec<u8>) -> Self {
        Self { sample_sex, par_aware: true }
    }

    /// Check if sample at given index is male
    #[inline]
    pub fn is_male(&self, sample_idx: usize) -> bool {
        self.sample_sex.get(sample_idx).map(|&s| s == 0).unwrap_or(false)
    }

    /// Count total number of male samples
    pub fn male_count(&self) -> usize {
        self.sample_sex.iter().filter(|&&s| s == 0).count()
    }

    /// Whether males have one copy at `chrom`:`pos` (1-based): on chrX, except in the
    /// pseudoautosomal regions when the context is PAR-aware.
    #[inline]
    pub fn males_hemizygous_at(&self, chrom: &str, pos: u32) -> bool {
        is_chrx_chromosome(chrom)
            && !(self.par_aware && CHRX_PARS.iter().any(|&(start, end)| (start..=end).contains(&pos)))
    }

    /// The sex codes where males are hemizygous (a son gets no allele from his father there, so
    /// the Mendelian checks leave father-son pairs out); `None` where they are diploid.
    pub fn hemizygous_sex(&self, chrom: &str, pos: u32) -> Option<&[u8]> {
        self.males_hemizygous_at(chrom, pos).then_some(self.sample_sex.as_slice())
    }
}

/// Check if a chromosome name indicates chrX
#[inline]
pub fn is_chrx_chromosome(chr: &str) -> bool {
    chr == "chrX" || chr == "X" || chr == "chrx" || chr == "x"
}

/// Check if a SNV is a transition (Ti) or transversion (Tv)
fn is_transition(ref_base: u8, alt_base: u8) -> Option<bool> {
    let ref_upper = ref_base.to_ascii_uppercase();
    let alt_upper = alt_base.to_ascii_uppercase();

    match (ref_upper, alt_upper) {
        // Transitions: A<->G, C<->T
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C') => Some(true),
        // Transversions: all other single-base substitutions
        (b'A', b'C') | (b'A', b'T') |
        (b'C', b'A') | (b'C', b'G') |
        (b'G', b'C') | (b'G', b'T') |
        (b'T', b'A') | (b'T', b'G') => Some(false),
        _ => None, // Not a simple SNV
    }
}

/// Calculate Ti/Tv events for equal-length ref/alt alleles
/// Returns (has_ti, has_tv) flags indicating if the allele contains any Ti or Tv events
fn calculate_ti_tv_events(ref_allele: &[u8], alt_allele: &[u8]) -> (bool, bool) {
    // Only process equal-length alleles
    if ref_allele.len() != alt_allele.len() {
        return (false, false);
    }

    let mut has_ti = false;
    let mut has_tv = false;

    // Check each position for Ti/Tv events
    for (ref_base, alt_base) in ref_allele.iter().zip(alt_allele.iter()) {
        if ref_base != alt_base {
            match is_transition(*ref_base, *alt_base) {
                Some(true) => has_ti = true,
                Some(false) => has_tv = true,
                None => {} // Not a valid substitution, skip
            }
        }
    }

    (has_ti, has_tv)
}

/// Convert a BCF record to UnifiedVariant format for unified processing.
///
/// This function extracts all necessary data from a rust-htslib bcf::Record
/// and packages it into a UnifiedVariant struct.
pub fn bcf_record_to_unified_variant<R: Read>(
    record: &bcf::Record,
    reader: &R,
    chr_cache: &mut ChromosomeCache,
) -> Result<UnifiedVariant> {
    let header = reader.header();

    // Extract chromosome name
    let rid = record.rid().context("Failed to get rid")?;
    let chrom = chr_cache.get_chr_name(rid, header)?.to_string();

    // Extract position (1-based)
    let pos = (record.pos() + 1) as u32;

    // Extract ID
    let id = String::from_utf8_lossy(&record.id()).to_string();

    // Extract alleles
    let alleles = record.alleles();
    let ref_allele = String::from_utf8_lossy(alleles[0]).to_string();
    let alt_alleles: Vec<String> = alleles[1..]
        .iter()
        .map(|a| String::from_utf8_lossy(a).to_string())
        .collect();

    // Extract QUAL
    let qual = record.qual();

    // Extract filters
    let filters: Vec<String> = record.filters()
        .map(|f| String::from_utf8_lossy(&header.id_to_name(f)).to_string())
        .collect();

    // Extract GT (genotypes)
    let sample_count = header.sample_count() as usize;
    let genotypes = record.genotypes()?;

    let ploidy = if sample_count > 0 {
        genotypes.get(0).len()
    } else {
        2
    };

    let mut gt_data = Vec::with_capacity(sample_count * ploidy);
    for sample_idx in 0..sample_count {
        let gt = genotypes.get(sample_idx);
        for j in 0..ploidy {
            match gt.get(j) {
                Some(bcf::record::GenotypeAllele::Unphased(a)) |
                Some(bcf::record::GenotypeAllele::Phased(a)) => {
                    gt_data.push(*a as i8);
                }
                Some(bcf::record::GenotypeAllele::UnphasedMissing) |
                Some(bcf::record::GenotypeAllele::PhasedMissing) |
                None => {
                    gt_data.push(-1);
                }
            }
        }
    }

    // Extract DP
    let dp: Vec<i32> = match record.format(b"DP").integer() {
        Ok(dp_values) => {
            (0..sample_count)
                .map(|i| dp_values.get(i).and_then(|v| v.first().copied()).unwrap_or(0))
                .collect()
        }
        Err(_) => vec![0; sample_count],
    };

    // Extract GQ
    let gq: Vec<i32> = match record.format(b"GQ").integer() {
        Ok(gq_values) => {
            (0..sample_count)
                .map(|i| gq_values.get(i).and_then(|v| v.first().copied()).unwrap_or(0))
                .collect()
        }
        Err(_) => vec![0; sample_count],
    };

    // Extract AD (optional)
    let ad: Option<(usize, Vec<i32>)> = match record.format(b"AD").integer() {
        Ok(ad_values) => {
            let n_alleles = alleles.len();
            let mut flat_ad = Vec::with_capacity(sample_count * n_alleles);
            for sample_idx in 0..sample_count {
                if let Some(sample_ad) = ad_values.get(sample_idx) {
                    for i in 0..n_alleles {
                        flat_ad.push(sample_ad.get(i).copied().unwrap_or(0));
                    }
                } else {
                    for _ in 0..n_alleles {
                        flat_ad.push(0);
                    }
                }
            }
            Some((n_alleles, flat_ad))
        }
        Err(_) => None,
    };

    Ok(UnifiedVariant {
        chrom,
        pos,
        id,
        ref_allele,
        alt_alleles,
        qual,
        filters,
        gt: (ploidy, gt_data),
        dp,
        gq,
        ad,
        rnc_empty: None,
        passthrough: None, // BCF record doesn't support pass-through
    })
}

/// Update singleton/doubleton and Ti/Tv counts for a sample
///
/// This function is called for each alt allele that a sample carries.
/// It updates the sample's singleton, private_doubleton, doubleton, ti, and tv counts.
///
/// For chrX males: Males are hemizygous (only one X chromosome), so they can only
/// contribute 1 allele copy. A male with genotype 1/1 on chrX has sample_alt_count=2
/// from the diploid encoding, but actually only has 1 copy. We adjust for this by
/// capping sample_alt_count at 1 for males on chrX, which means:
/// - Males cannot have private doubletons on chrX (requires 2 copies in one individual)
/// - Males contribute to singletons (AC=1) or doubletons (AC=2, shared with another sample)
#[inline]
fn update_sample_singleton_titv(
    sample_stats: &mut SampleStats,
    is_multiallelic: bool,
    alt_allele_total: i32,
    sample_alt_count: i32,
    has_ti: bool,
    has_tv: bool,
    is_male_chrx: bool,
) {
    // For chrX males, cap sample_alt_count at 1 (hemizygous - only one X chromosome)
    let effective_sample_alt_count = if is_male_chrx {
        sample_alt_count.min(1)
    } else {
        sample_alt_count
    };

    // Singleton/doubleton detection
    if is_multiallelic {
        // Singleton: allele appears exactly once across all samples (one het)
        if alt_allele_total == 1 && effective_sample_alt_count == 1 {
            sample_stats.singleton_multi += 1;
        }
        // Private doubleton: one homozygous call (two copies in one sample)
        // Note: Males on chrX cannot have private doubletons (effective_sample_alt_count capped at 1)
        else if alt_allele_total == 2 && effective_sample_alt_count == 2 {
            sample_stats.private_doubleton_multi += 1;
        }
        // Doubleton: appears exactly twice (two het calls, or one male + one other on chrX)
        else if alt_allele_total == 2 && effective_sample_alt_count == 1 {
            sample_stats.doubleton_multi += 1;
        }
    } else {
        // Biallelic
        if alt_allele_total == 1 && effective_sample_alt_count == 1 {
            sample_stats.singleton_bi += 1;
        }
        // Private doubleton: Males on chrX cannot have this (effective_sample_alt_count capped at 1)
        else if alt_allele_total == 2 && effective_sample_alt_count == 2 {
            sample_stats.private_doubleton_bi += 1;
        }
        else if alt_allele_total == 2 && effective_sample_alt_count == 1 {
            sample_stats.doubleton_bi += 1;
        }
    }

    // Track Ti/Tv for this sample (count variants, not allele copies)
    if is_multiallelic {
        if has_ti {
            sample_stats.ti_multi += 1;
        }
        if has_tv {
            sample_stats.tv_multi += 1;
        }
    } else {
        if has_ti {
            sample_stats.ti_bi += 1;
        }
        if has_tv {
            sample_stats.tv_bi += 1;
        }
    }
}

/// Calculate per-allele pooled allele balance for heterozygotes: sum(alt_depth) / sum(ref_depth + alt_depth)
/// Returns Vec of (sum_alt_depth, sum_total_depth) for each alt allele.
/// Only counts 0/X heterozygotes (not compound hets like 1/2).
/// Pooled ratio weights each read equally, giving more influence to higher-coverage samples.
/// Expected value is 0.5 for perfect allelic balance.
#[inline]
fn calculate_abhet_pooled_from_ad(
    gt_data: &[i8],
    ad_data: &[i32],
    ploidy: usize,
    n_alleles: usize,
    sample_count: usize,
    sample_filter: Option<&Vec<bool>>,
    masked_genotypes: &[bool],
) -> Vec<(f64, f64)> {
    let num_alts = n_alleles - 1;
    let mut per_allele_sums: Vec<(f64, f64)> = vec![(0.0, 0.0); num_alts];

    for sample_idx in 0..sample_count {
        let gt_start = sample_idx * ploidy;
        let allele1 = gt_data[gt_start];
        let allele2 = if ploidy > 1 { gt_data[gt_start + 1] } else { allele1 };

        // Only count 0/X heterozygotes (ref + one alt allele)
        // Skip homozygotes (0/0, 1/1, etc.) and compound hets (1/2, etc.)
        let alt_allele = if allele1 == 0 && allele2 > 0 {
            allele2 as usize
        } else if allele2 == 0 && allele1 > 0 {
            allele1 as usize
        } else {
            continue; // Not a 0/X het
        };

        // Skip samples not in FAM file
        if let Some(filter) = sample_filter {
            if !filter[sample_idx] {
                continue;
            }
        }

        // Skip samples that failed QC (GQ/DP thresholds)
        if masked_genotypes[sample_idx] {
            continue;
        }

        let ad_start = sample_idx * n_alleles;
        if ad_start + alt_allele < ad_data.len() {
            let ref_depth = ad_data[ad_start] as f64;
            let alt_depth = ad_data[ad_start + alt_allele] as f64;
            let total = ref_depth + alt_depth;
            if total > 0.0 {
                let allele_idx = alt_allele - 1; // Convert to 0-indexed for Vec
                per_allele_sums[allele_idx].0 += alt_depth;
                per_allele_sums[allele_idx].1 += total;
            }
        }
    }

    per_allele_sums
}

pub fn classify_variant_type(ref_allele: &[u8], alt_alleles: &[Vec<u8>]) -> (String, bool) {
    let ref_len = ref_allele.len();
    let mut has_snv = false;
    let mut multi_snp = false;
    let mut insertion_lengths = Vec::new();
    let mut deletion_lengths = Vec::new();

    for alt in alt_alleles {
        let alt_len = alt.len();

        if ref_len == 1 && alt_len == 1 {
            if has_snv {
                multi_snp = true;
            }
            has_snv = true;
        } else if alt_len > ref_len {
            let insert_len = alt_len - ref_len;
            insertion_lengths.push(insert_len);
        } else if alt_len < ref_len {
            let delete_len = ref_len - alt_len;
            deletion_lengths.push(delete_len);
        } else if ref_len > 1 && alt_len > 1 && ref_len == alt_len {
            multi_snp = true;
            has_snv = true;
        }
    }

    let has_insertion = !insertion_lengths.is_empty();
    let has_deletion = !deletion_lengths.is_empty();

    // Check if we have multiple different indels
    let multi_indel = if has_insertion && has_deletion {
        // Mix of insertions and deletions
        true
    } else if has_insertion && insertion_lengths.len() > 1 {
        // Multiple insertions - check if they have different lengths
        let first_len = insertion_lengths[0];
        insertion_lengths.iter().any(|&len| len != first_len)
    } else if has_deletion && deletion_lengths.len() > 1 {
        // Multiple deletions - check if they have different lengths
        let first_len = deletion_lengths[0];
        deletion_lengths.iter().any(|&len| len != first_len)
    } else {
        false
    };

    let vtype = if multi_indel && has_snv {
        // Multiple different indels mixed with SNVs
        "MULTI_MIX"
    } else if multi_indel {
        // Multiple different indels only
        "MULTI_INDEL"
    } else {
        match (has_snv, has_insertion, has_deletion, multi_snp) {
            (true, false, false, true) => "MULTI_SNP",
            (true, false, false, false) => "SNV",
            (false, true, false, false) => "Insertion",
            (false, false, true, false) => "Deletion",
            (false, true, true, false) => "MULTI_INDEL", // This case is now redundant but kept for clarity
            (true, true, false, _) | (true, false, true, _) => "MULTI_MIX",
            _ => "UNKNOWN",
        }
    };

    (vtype.to_string(), alt_alleles.len() > 1)
}


/// Constants for chrX male het binomial test
/// Expected error rate per male sample (0.01% = random sequencing/mapping/calling errors)
const MALE_HET_ERROR_RATE: f64 = 0.0001;
/// Acceptable false positive rate (0.01% = very conservative)
const MALE_HET_FALSE_POSITIVE_RATE: f64 = 0.0001;

/// Calculate the critical threshold for male het count using Poisson approximation.
/// Returns the value k where P(X <= k) >= (1 - false_positive_rate) under Poisson(lambda).
/// If observed male_het_count > threshold, the variant has significantly more male hets
/// than expected by random error alone.
pub fn calculate_male_het_threshold(male_sample_count: usize) -> u32 {
    if male_sample_count == 0 {
        return 0;
    }

    // Poisson approximation: lambda = N * e
    let lambda = male_sample_count as f64 * MALE_HET_ERROR_RATE;
    let target_cdf = 1.0 - MALE_HET_FALSE_POSITIVE_RATE;

    // Calculate Poisson CDF iteratively until we reach target
    // P(X <= k) = sum_{i=0}^{k} (lambda^i * e^(-lambda)) / i!
    let exp_neg_lambda = (-lambda).exp();
    let mut cdf = 0.0;
    let mut pmf = exp_neg_lambda; // P(X=0)
    let mut k: u32 = 0;

    // Find smallest k where CDF >= target
    loop {
        cdf += pmf;
        if cdf >= target_cdf {
            return k;
        }
        k += 1;
        // P(X=k) = P(X=k-1) * lambda / k
        pmf *= lambda / k as f64;

        // Safety limit to prevent infinite loop
        if k > 10000 {
            return k;
        }
    }
}

pub fn calculate_recommended_drop(record: &VariantRecord, thresholds: &QcThresholds, male_sample_count: Option<usize>) -> u8 {
    // Combined QC metrics logic:
    // Drop if:
    // 1. CallRate < threshold
    // 2. Monomorphic
    // 3. Low QUAL (< 100)
    // 4. Failed GLNexus
    // 5. High depth (MeanDepth > high_dp threshold)
    // 6. All samples are missing or failed QC (zero passing genotypes)
    // 7. ChrX: Excessive male het calls (binomial test)

    let call_rate = record.stats.call_rate();
    let mean_depth = record.stats.mean_depth();
    let hi_depth = if mean_depth > thresholds.high_dp as f64 { 1 } else { 0 };

    // Check if all samples are missing or failed QC
    if record.stats.sum_clean() == 0 {
        return 1;
    }

    if call_rate < thresholds.callrate_threshold {
        return 1;
    }

    if record.mono == 1 {
        return 1;
    }

    if record.qual < 100.0 {
        return 1;
    }

    if record.glnexus_pass == 0 {
        return 1;
    }

    if hi_depth == 1 {
        return 1;
    }

    // ChrX male het test: if male_het_count exceeds threshold, flag for drop
    // This indicates a systematic problem (PAR, segdup, mismapping) not random error
    if let Some(male_count) = male_sample_count {
        if record.stats.is_chrx_mode() && male_count > 0 {
            let threshold = calculate_male_het_threshold(male_count);
            if record.stats.male_het_count > threshold {
                return 1;
            }
        }
    }

    0
}

/// Process a unified variant and return a VariantRecord plus masked_genotypes
/// This is a format-agnostic version that works with UnifiedVariant from any source
/// Returns (VariantRecord, Vec<bool>) where Vec<bool> indicates which samples had their GT masked
pub fn process_unified_variant(
    variant: &UnifiedVariant,
    thresholds: &QcThresholds,
    sample_stats: &mut [SampleStats],
    sample_filter: Option<&Vec<bool>>,
    chrx_context: Option<&ChrXContext>,
) -> Result<(VariantRecord, Vec<bool>)> {
    let chr = variant.chrom.clone();
    let pos = variant.pos as i64;
    let rs_id = variant.id.clone();
    let ref_allele = variant.ref_allele.clone();
    let alt_alleles = variant.alt_alleles.clone();
    let qual = variant.qual;

    // Determine variant type
    let alt_bytes: Vec<Vec<u8>> = alt_alleles.iter().map(|s| s.as_bytes().to_vec()).collect();
    let (vtype, _multi_indel) = classify_variant_type(ref_allele.as_bytes(), &alt_bytes);

    let num_alts = alt_alleles.len();
    let multiallele = if num_alts > 1 { 1 } else { 0 };

    // Males are hemizygous at this site, so it needs the chrX handling
    let is_chrx_variant = chrx_context.is_some_and(|ctx| ctx.males_hemizygous_at(&chr, variant.pos));

    // Initialize genotype statistics - use chrX mode if applicable
    let mut stats = if is_chrx_variant {
        GenotypeStats::new_chrx(num_alts)
    } else {
        GenotypeStats::new(num_alts)
    };

    // Calculate Ti/Tv for each alt allele
    let ti_tv_events: Vec<(bool, bool)> = alt_alleles.iter()
        .map(|alt| calculate_ti_tv_events(ref_allele.as_bytes(), alt.as_bytes()))
        .collect();

    // Get data from variant
    let (ploidy, gt_data) = &variant.gt;
    let dp_data = &variant.dp;
    let gq_data = &variant.gq;

    let sample_count = dp_data.len();

    // Track which samples have their genotype masked (failed QC or male het on chrX)
    let mut masked_genotypes = vec![false; sample_count];

    // Track samples with each alt allele for efficient singleton/doubleton pass
    // Each entry: (sample_idx, sample_alt_count) where sample_alt_count is 1 or 2
    let mut samples_with_alt: Vec<Vec<(usize, u8)>> = vec![Vec::new(); num_alts];

    // Per-sample pass. Outside chrX mode, sites with two GT entries per sample and per-sample
    // arrays of the expected lengths take the fast pass, which also pools the allele balance;
    // everything else takes the general pass (same results, one loop over the alts per sample).
    let fast = !is_chrx_variant
        && *ploidy == 2
        && gt_data.len() >= 2 * sample_count
        && gq_data.len() >= sample_count
        && sample_stats.len() >= sample_count
        && sample_filter.is_none_or(|f| f.len() >= sample_count)
        && variant.ad.as_ref().is_none_or(|(n_alleles, _)| *n_alleles == num_alts + 1);
    let mut fast_abhet_sums = None;
    if fast {
        let site = FastSite {
            gt: &gt_data[..2 * sample_count],
            dp: dp_data,
            gq: &gq_data[..sample_count],
            ad: variant.ad.as_ref().map(|(_, ad)| ad.as_slice()),
            filter: sample_filter.map(|f| &f[..sample_count]),
            num_alts,
            min_dp: thresholds.min_dp,
            min_gq: thresholds.min_gq,
            count_indels: if multiallele == 0 {
                vtype == "Insertion" || vtype == "Deletion" || vtype == "MULTI_INDEL"
            } else {
                vtype == "MULTI_INDEL" || vtype == "MULTI_MIX"
            },
        };
        let stats_rows = &mut sample_stats[..sample_count];
        let sums = if multiallele == 0 {
            sample_pass_fast::<false>(&site, &mut stats, stats_rows, &mut masked_genotypes, &mut samples_with_alt)
        } else {
            sample_pass_fast::<true>(&site, &mut stats, stats_rows, &mut masked_genotypes, &mut samples_with_alt)
        };
        fast_abhet_sums = Some(sums);
    } else {
        sample_pass_general(
            variant,
            thresholds,
            sample_stats,
            sample_filter,
            chrx_context,
            is_chrx_variant,
            &vtype,
            &mut stats,
            &mut masked_genotypes,
            &mut samples_with_alt,
        );
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Singleton/Doubleton tracking (optimized: only iterate samples with alt alleles)
    // NOW we have FINAL allele counts, so singleton/doubleton detection is correct
    // ═══════════════════════════════════════════════════════════════════════

    // Only do singleton pass if we have enough samples
    // total_alleles counts allele copies: 10 alleles = 5 diploid samples
    let total_alleles = stats.total_allele_count.get(0).copied().unwrap_or(0);
    if total_alleles >= 10 {
        let is_multiallelic = num_alts > 1;

        // Iterate only over samples that have each alt allele (tracked during first pass)
        for alt_idx in 0..num_alts {
            let alt_allele_total = stats.alt_allele_count[alt_idx] as i32;
            let (has_ti, has_tv) = ti_tv_events[alt_idx];

            for &(sample_idx, sample_alt_count) in &samples_with_alt[alt_idx] {
                if let Some(s) = sample_stats.get_mut(sample_idx) {
                    // Check if this is a male on chrX (hemizygous - only one X chromosome)
                    let is_male_chrx = is_chrx_variant
                        && chrx_context
                            .map(|ctx| ctx.is_male(sample_idx))
                            .unwrap_or(false);

                    update_sample_singleton_titv(
                        s,
                        is_multiallelic,
                        alt_allele_total,
                        sample_alt_count as i32,
                        has_ti,
                        has_tv,
                        is_male_chrx,
                    );
                }
            }
        }
    }

    // Calculate AN, AC, AF
    let mut an = 0i32;
    let mut ac = vec![0i32; num_alts];
    let mut af = vec![0.0f64; num_alts];

    for alt_idx in 0..num_alts {
        ac[alt_idx] = stats.alt_allele_count[alt_idx] as i32;
        an = stats.total_allele_count[alt_idx] as i32; // Same for all alts
        if an > 0 {
            af[alt_idx] = ac[alt_idx] as f64 / an as f64;
        }
    }

    // Check if monomorphic (no segregating variation)
    // Biallelic: all ref (AC=0) or all alt (AC=AN, AF=1.0)
    // Multiallelic: all ref only (all AC=0)
    let mono = if ac.iter().all(|&c| c == 0) {
        1 // All reference
    } else if num_alts == 1 && an > 0 && ac[0] == an {
        1 // Biallelic, all homozygous alt
    } else {
        0
    };

    // Check GLnexus PASS (QUAL >= 100)
    let glnexus_pass = if qual >= 100.0 { 1 } else { 0 };

    // Calculate per-allele ABHet if AD is available (only for passing genotypes)
    // Uses pooled ratio: sum(alt_depth) / sum(total_depth) for each alt allele's 0/X hets
    let abhet = match (&variant.ad, fast_abhet_sums) {
        (Some(_), Some(sums)) => format_abhet(&sums),
        (Some((n_alleles, ad_data)), None) => format_abhet(&calculate_abhet_pooled_from_ad(
            gt_data,
            ad_data,
            *ploidy,
            *n_alleles,
            sample_count,
            sample_filter,
            &masked_genotypes,
        )),
        (None, _) => ".".to_string(),
    };

    Ok((VariantRecord {
        chr,
        pos,
        stats,
        rs_id,
        ref_allele,
        alt_alleles,
        vtype,
        multiallele,
        qual,
        glnexus_pass,
        mono,
        abhet,
        an,
        ac,
        af,
    }, masked_genotypes))
}

/// ABHet column text: one pooled ratio per alt allele, "{:.4}" with trailing zeros trimmed, or
/// "." for an allele without AD from passing 0/X hets (or for a site without alt alleles).
fn format_abhet(per_allele_sums: &[(f64, f64)]) -> String {
    let formatted: Vec<String> = per_allele_sums
        .iter()
        .map(|(sum_alt, sum_total)| {
            if *sum_total > 0.0 {
                let ratio = sum_alt / sum_total;
                let formatted = format!("{:.4}", ratio);
                formatted.trim_end_matches('0').trim_end_matches('.').to_string()
            } else {
                ".".to_string()
            }
        })
        .collect();

    if formatted.is_empty() {
        ".".to_string()
    } else {
        formatted.join(",")
    }
}

/// Per-sample pass for any site: chrX mode, haploid or mixed-ploidy GT, short per-sample arrays,
/// AD with an unexpected number of values per sample. Walks every alt allele for every sample.
#[allow(clippy::too_many_arguments)]
fn sample_pass_general(
    variant: &UnifiedVariant,
    thresholds: &QcThresholds,
    sample_stats: &mut [SampleStats],
    sample_filter: Option<&Vec<bool>>,
    chrx_context: Option<&ChrXContext>,
    is_chrx_variant: bool,
    vtype: &str,
    stats: &mut GenotypeStats,
    masked_genotypes: &mut [bool],
    samples_with_alt: &mut [Vec<(usize, u8)>],
) {
    let (ploidy, gt_data) = &variant.gt;
    let dp_data = &variant.dp;
    let gq_data = &variant.gq;
    let sample_count = dp_data.len();
    let num_alts = variant.alt_alleles.len();
    let multiallele = if num_alts > 1 { 1 } else { 0 };

    let mut total_depth: i64 = 0;
    let mut depth_count: u32 = 0;
    for sample_idx in 0..sample_count {
        // Check sample filter
        if let Some(filter) = sample_filter {
            if !filter[sample_idx] {
                continue;
            }
        }

        // Get genotype for this sample
        let gt_start = sample_idx * ploidy;
        let allele1 = gt_data[gt_start];
        let allele2 = if *ploidy > 1 { gt_data[gt_start + 1] } else { allele1 };

        let dp = dp_data[sample_idx];
        let gq = gq_data[sample_idx];

        // Check if missing. Partial-missing genotypes (e.g. ./1) still get the
        // DP/GQ check; if they fail, mask to ./. and count as set_missing like any
        // other QC failure. Fully-missing and passing partial-missing count as missing.
        if allele1 < 0 || allele2 < 0 {
            let partial_missing = (allele1 < 0) != (allele2 < 0);
            let passes_qc = dp >= thresholds.min_dp && gq >= thresholds.min_gq;
            if partial_missing && !passes_qc {
                masked_genotypes[sample_idx] = true;
                stats.gt_failed += 1;
                if let Some(s) = sample_stats.get_mut(sample_idx) {
                    if multiallele == 0 {
                        s.set_missing_bi += 1;
                        if dp > 0 {
                            s.ind_depth_sum_bi += dp as i64;
                        }
                    } else {
                        s.set_missing_multi += 1;
                        if dp > 0 {
                            s.ind_depth_sum_multi += dp as i64;
                        }
                    }
                }
            } else {
                // Partial-missing passing QC contributes its one valid allele to
                // AN/AC. Fully-missing contributes nothing. Both still count as
                // missing for variant- and per-sample missing stats.
                if partial_missing {
                    let valid_allele = if allele1 >= 0 { allele1 } else { allele2 } as usize;
                    for alt_idx in 0..num_alts {
                        stats.total_allele_count[alt_idx] += 1;
                        if valid_allele == alt_idx + 1 {
                            stats.alt_allele_count[alt_idx] += 1;
                        }
                    }
                }
                stats.missing += 1;
                if let Some(s) = sample_stats.get_mut(sample_idx) {
                    if multiallele == 0 {
                        s.missing_bi += 1;
                    } else {
                        s.missing_multi += 1;
                    }
                }
            }
            continue;
        }

        // Check QC thresholds
        let passes_qc = dp >= thresholds.min_dp && gq >= thresholds.min_gq;

        // Determine genotype category
        let a1 = allele1 as usize;
        let a2 = allele2 as usize;

        // ChrX: Check for invalid male heterozygous call
        let is_male = if let Some(ctx) = chrx_context {
            ctx.is_male(sample_idx)
        } else {
            false
        };
        let is_het_genotype = a1 != a2;
        let male_het_error = is_chrx_variant && is_male && is_het_genotype;

        // Handle male het error: count it (only if passes QC) and skip normal processing
        // Male hets on chrX are errors - they are counted in FailRA (not PassRA)
        // since males are hemizygous on chrX and het calls are invalid
        if male_het_error {
            if passes_qc {
                stats.male_het_count += 1;
            }
            stats.gt_failed += 1;

            // Track in FailRA (male het errors are always failures)
            for alt_idx in 0..num_alts {
                let alt_allele = alt_idx + 1;
                // Ref/alt het (0/X)
                if (a1 == 0 && a2 == alt_allele) || (a1 == alt_allele && a2 == 0) {
                    stats.fail_ra_male[alt_idx] += 1;
                }
                // Compound het (X/Y where X,Y > 0) - track for lowest allele only to prevent double-counting
                else if a1 > 0 && a2 > 0 && a1 != a2 {
                    let min_allele = std::cmp::min(a1, a2);
                    if min_allele == alt_allele {
                        stats.fail_ra_male[alt_idx] += 1;
                    }
                }
            }

            // Update sample stats for masked genotype (only if fails QC thresholds)
            // Male hets that pass QC are masked but not counted as "set missing" since
            // they're excluded due to biological impossibility, not quality issues
            if !passes_qc {
                if let Some(s) = sample_stats.get_mut(sample_idx) {
                    if multiallele == 0 {
                        s.set_missing_bi += 1;
                        if dp > 0 {
                            s.ind_depth_sum_bi += dp as i64;
                        }
                    } else {
                        s.set_missing_multi += 1;
                        if dp > 0 {
                            s.ind_depth_sum_multi += dp as i64;
                        }
                    }
                }
            }

            // Note: depth is NOT accumulated for male hets - they are excluded from MeanDepth
            // (consistent with VCF path behavior)

            // Mark this genotype as masked
            masked_genotypes[sample_idx] = true;

            continue;
        }

        // Accumulate depth stats
        if dp > 0 {
            total_depth += dp as i64;
            depth_count += 1;
        }

        // Detect compound het (e.g., 1/2, 1/3, 2/3) - count ONCE per sample, before per-allele loop
        // For compound hets, we track each pair separately (1/2, 1/3, 2/3, etc.)
        let is_compound_het = a1 > 0 && a2 > 0 && a1 != a2;
        if is_compound_het {
            // Calculate pair index for the compound het
            // Pairs are ordered: (1,2)=0, (1,3)=1, ..., (1,N)=N-2, (2,3)=N-1, (2,4)=N, ...
            // For 1-indexed alleles (i, j) where i < j:
            // Convert to 0-indexed: i' = i-1, j' = j-1
            // index = num_alts * i' - i' * (i' + 1) / 2 + j' - i' - 1
            let (min_allele, max_allele) = if a1 < a2 { (a1, a2) } else { (a2, a1) };
            let i = min_allele as usize - 1; // 0-indexed
            let j = max_allele as usize - 1; // 0-indexed
            let pair_idx = num_alts * i - i * (i + 1) / 2 + j - i - 1;

            if passes_qc {
                stats.pass_compound_het[pair_idx] += 1;
                // ChrX mode: compound hets only for females (males can't have compound hets)
                if is_chrx_variant {
                    stats.pass_compound_het_female[pair_idx] += 1;
                }
            } else {
                stats.fail_compound_het[pair_idx] += 1;
                if is_chrx_variant {
                    stats.fail_compound_het_female[pair_idx] += 1;
                }
            }
        }

        for alt_idx in 0..num_alts {
            let alt_allele = alt_idx + 1; // 1-indexed allele number

            let is_ref_ref = a1 == 0 && a2 == 0;
            let is_het = (a1 == 0 && a2 == alt_allele) || (a1 == alt_allele && a2 == 0);
            let is_hom_alt = a1 == alt_allele && a2 == alt_allele;

            if passes_qc {
                if is_ref_ref {
                    stats.pass_rr[alt_idx] += 1;
                } else if is_het {
                    stats.pass_ra[alt_idx] += 1;
                } else if is_hom_alt {
                    stats.pass_aa[alt_idx] += 1;
                }
                // Note: compound hets are counted separately in pass_compound_het (before this loop)

                // Count alt alleles for AC/AF calculation
                // For chrX males (hemizygous), count only once; for diploid, count each allele
                let is_chrx_male = is_chrx_variant && is_male;
                if is_chrx_male {
                    // Hemizygous: a1 == a2, count once
                    if a1 == alt_allele {
                        stats.alt_allele_count[alt_idx] += 1;
                    }
                } else {
                    // Diploid: count each allele independently
                    if a1 == alt_allele {
                        stats.alt_allele_count[alt_idx] += 1;
                    }
                    if a2 == alt_allele {
                        stats.alt_allele_count[alt_idx] += 1;
                    }
                }

                // Count total alleles for ALL passing genotypes
                // ChrX males contribute 1 allele (hemizygous), others contribute 2 (diploid)
                if is_chrx_male {
                    stats.total_allele_count[alt_idx] += 1;
                } else {
                    stats.total_allele_count[alt_idx] += 2;
                }

                // Track sample for singleton/doubleton pass (only if has this alt allele)
                let sample_alt_count = (if a1 == alt_allele { 1u8 } else { 0 })
                    + (if a2 == alt_allele { 1u8 } else { 0 });
                if sample_alt_count > 0 {
                    samples_with_alt[alt_idx].push((sample_idx, sample_alt_count));
                }
            } else {
                if is_ref_ref {
                    stats.fail_rr[alt_idx] += 1;
                } else if is_het {
                    stats.fail_ra[alt_idx] += 1;
                } else if is_hom_alt {
                    stats.fail_aa[alt_idx] += 1;
                }
                // Note: compound hets are counted separately in fail_compound_het (before this loop)
            }

            // ChrX mode: also track by sex
            if is_chrx_variant {
                if passes_qc {
                    if is_ref_ref {
                        if is_male {
                            stats.pass_rr_male[alt_idx] += 1;
                        } else {
                            stats.pass_rr_female[alt_idx] += 1;
                        }
                    } else if is_het {
                        // For het: only females can be here (males were caught earlier)
                        stats.pass_ra_female[alt_idx] += 1;
                    } else if is_hom_alt {
                        if is_male {
                            stats.pass_aa_male[alt_idx] += 1;
                        } else {
                            stats.pass_aa_female[alt_idx] += 1;
                        }
                    }
                    // Note: compound hets tracked separately in pass_compound_het_female (before this loop)
                } else {
                    if is_ref_ref {
                        if is_male {
                            stats.fail_rr_male[alt_idx] += 1;
                        } else {
                            stats.fail_rr_female[alt_idx] += 1;
                        }
                    } else if is_het {
                        stats.fail_ra_female[alt_idx] += 1;
                    } else if is_hom_alt {
                        if is_male {
                            stats.fail_aa_male[alt_idx] += 1;
                        } else {
                            stats.fail_aa_female[alt_idx] += 1;
                        }
                    }
                    // Note: compound hets tracked separately in fail_compound_het_female (before this loop)
                }
            }
        }

        // Count gt_failed once per sample (outside alt_idx loop)
        if !passes_qc && (allele1 >= 0 && allele2 >= 0) {
            stats.gt_failed += 1;
            // Mark this genotype as masked (failed QC)
            masked_genotypes[sample_idx] = true;
        }

        // Update sample statistics
        if let Some(s) = sample_stats.get_mut(sample_idx) {
            if multiallele == 0 {
                // Biallelic - only count passing genotypes in totals
                if passes_qc {
                    if a1 == 0 && a2 == 0 {
                        s.total_nrr_bi += 1;
                    } else if (a1 == 0) != (a2 == 0) {
                        s.total_nra_bi += 1;
                    } else if a1 > 0 && a1 == a2 {
                        s.total_naa_bi += 1;
                    }
                }
                if !passes_qc {
                    s.set_missing_bi += 1;
                }
                // Track depth per sample
                if dp > 0 {
                    s.ind_depth_sum_bi += dp as i64;
                }
                // Track indels per sample
                if passes_qc && (vtype == "Insertion" || vtype == "Deletion" || vtype == "MULTI_INDEL") {
                    s.non_missing_indels_bi += 1;
                }
                // Ti/Tv counting moved to second pass (requires total_alleles >= 10)
            } else {
                // Multiallelic - only count passing genotypes in totals
                if passes_qc {
                    if a1 == 0 && a2 == 0 {
                        s.total_nrr_multi += 1;
                    } else if (a1 == 0) != (a2 == 0) {
                        s.total_nra_multi += 1;
                    } else if a1 > 0 && a1 == a2 {
                        s.total_naa_multi += 1;
                    } else if a1 > 0 && a2 > 0 && a1 != a2 {
                        // Compound het counts as AA for multiallelic
                        s.total_naa_multi += 1;
                    }
                }
                if !passes_qc {
                    s.set_missing_multi += 1;
                }
                // Track depth per sample
                if dp > 0 {
                    s.ind_depth_sum_multi += dp as i64;
                }
                // Track indels per sample (MULTI_INDEL or MULTI_MIX contain indel components)
                if passes_qc && (vtype == "MULTI_INDEL" || vtype == "MULTI_MIX") {
                    s.non_missing_indels_multi += 1;
                }
                // Ti/Tv counting moved to second pass (requires total_alleles >= 10)
            }
        }
    }

    stats.total_depth = total_depth;
    stats.depth_count = depth_count;
}

/// Inputs of the fast per-sample pass: a site outside chrX mode with two GT entries per sample,
/// every per-sample slice covering exactly `dp.len()` samples, and AD (if any) with one value per
/// allele per sample.
struct FastSite<'a> {
    gt: &'a [i8],
    dp: &'a [i32],
    gq: &'a [i32],
    ad: Option<&'a [i32]>,
    filter: Option<&'a [bool]>,
    num_alts: usize,
    min_dp: i32,
    min_gq: i32,
    /// The site's type counts towards the per-sample non-missing indel count.
    count_indels: bool,
}

/// The per-sample counters a site updates: the biallelic set or the multiallelic set.
struct SampleCounters<'a> {
    nrr: &'a mut u32,
    nra: &'a mut u32,
    naa: &'a mut u32,
    missing: &'a mut u32,
    set_missing: &'a mut u32,
    depth_sum: &'a mut i64,
    indels: &'a mut u32,
}

#[inline(always)]
fn sample_counters<const MULTI: bool>(s: &mut SampleStats) -> SampleCounters<'_> {
    if MULTI {
        SampleCounters {
            nrr: &mut s.total_nrr_multi,
            nra: &mut s.total_nra_multi,
            naa: &mut s.total_naa_multi,
            missing: &mut s.missing_multi,
            set_missing: &mut s.set_missing_multi,
            depth_sum: &mut s.ind_depth_sum_multi,
            indels: &mut s.non_missing_indels_multi,
        }
    } else {
        SampleCounters {
            nrr: &mut s.total_nrr_bi,
            nra: &mut s.total_nra_bi,
            naa: &mut s.total_naa_bi,
            missing: &mut s.missing_bi,
            set_missing: &mut s.set_missing_bi,
            depth_sum: &mut s.ind_depth_sum_bi,
            indels: &mut s.non_missing_indels_bi,
        }
    }
}

/// Per-sample pass for the common case (see `FastSite`), with the same results as
/// `sample_pass_general`. A genotype only touches the alt alleles it carries; the counts every
/// alt gets alike (passing and failing 0/0 calls, allele totals) are summed once and added to
/// each alt at the end. 0/0 calls, the bulk of most sites, are counted in the loop itself
/// without branching on the QC outcome; every other call goes to `OtherCalls::add`. The pass
/// also pools the allele balance of passing 0/X hets (the AD pass of the general path) and
/// returns the per-alt (sum alt depth, sum ref+alt depth), accumulated in sample order.
/// `MULTI` picks the multiallelic per-sample counters (more than one alt allele).
fn sample_pass_fast<const MULTI: bool>(
    site: &FastSite,
    stats: &mut GenotypeStats,
    sample_stats: &mut [SampleStats],
    masked_genotypes: &mut [bool],
    samples_with_alt: &mut [Vec<(usize, u8)>],
) -> Vec<(f64, f64)> {
    let n = site.dp.len();
    let gt = &site.gt[..2 * n];
    let dp_data = &site.dp[..n];
    let gq_data = &site.gq[..n];
    let filter = site.filter.map(|f| &f[..n]);
    let sample_stats = &mut sample_stats[..n];
    let masked_genotypes = &mut masked_genotypes[..n];
    let num_alts = site.num_alts;
    let mut other = OtherCalls {
        site,
        pass_ra: &mut stats.pass_ra[..num_alts],
        pass_aa: &mut stats.pass_aa[..num_alts],
        fail_ra: &mut stats.fail_ra[..num_alts],
        fail_aa: &mut stats.fail_aa[..num_alts],
        alt_count: &mut stats.alt_allele_count[..num_alts],
        pass_compound_het: &mut stats.pass_compound_het,
        fail_compound_het: &mut stats.fail_compound_het,
        samples_with_alt: &mut samples_with_alt[..num_alts],
        abhet_sums: vec![(0.0, 0.0); num_alts],
        counts: OtherCounts::default(),
    };

    let mut rr_pass = 0u32;
    let mut rr_fail = 0u32;
    let mut rr_depth = 0i64;
    let mut rr_depth_count = 0u32;
    for sample_idx in 0..n {
        if let Some(filter) = filter {
            if !filter[sample_idx] {
                continue;
            }
        }
        let allele1 = gt[2 * sample_idx];
        let allele2 = gt[2 * sample_idx + 1];
        let dp = dp_data[sample_idx];
        let passes_qc = (dp >= site.min_dp) & (gq_data[sample_idx] >= site.min_gq);
        let s = &mut sample_stats[sample_idx];
        if (allele1 | allele2) == 0 {
            let c = sample_counters::<MULTI>(s);
            let pass = passes_qc as u32;
            let depth = dp.max(0) as i64;
            rr_pass += pass;
            rr_fail += 1 - pass;
            rr_depth += depth;
            rr_depth_count += (dp > 0) as u32;
            *c.depth_sum += depth;
            *c.nrr += pass;
            *c.set_missing += 1 - pass;
            masked_genotypes[sample_idx] = !passes_qc;
            if site.count_indels {
                *c.indels += pass;
            }
        } else {
            other.add::<MULTI>(sample_idx, allele1, allele2, dp, passes_qc, s, &mut masked_genotypes[sample_idx]);
        }
    }

    let OtherCalls { abhet_sums, counts, .. } = other;
    let called_pass = rr_pass + counts.called_pass;
    for alt_idx in 0..num_alts {
        stats.pass_rr[alt_idx] += rr_pass;
        stats.fail_rr[alt_idx] += rr_fail;
        stats.total_allele_count[alt_idx] += 2 * called_pass + counts.partial_pass;
    }
    stats.missing += counts.missing;
    stats.gt_failed += rr_fail + counts.gt_failed;
    stats.total_depth = rr_depth + counts.total_depth;
    stats.depth_count = rr_depth_count + counts.depth_count;

    abhet_sums
}

/// Site-wide counts from the calls `OtherCalls::add` handles.
#[derive(Default)]
struct OtherCounts {
    called_pass: u32,  // passing called genotypes (2 alleles each)
    partial_pass: u32, // passing partial-missing genotypes (1 allele each)
    missing: u32,
    gt_failed: u32,
    total_depth: i64,
    depth_count: u32,
}

/// The fast pass's handling of every call that is not 0/0: missing and partial-missing calls,
/// hets, hom-alts and compound hets, passing or failing.
struct OtherCalls<'a> {
    site: &'a FastSite<'a>,
    pass_ra: &'a mut [u32],
    pass_aa: &'a mut [u32],
    fail_ra: &'a mut [u32],
    fail_aa: &'a mut [u32],
    alt_count: &'a mut [u32],
    pass_compound_het: &'a mut [u32],
    fail_compound_het: &'a mut [u32],
    samples_with_alt: &'a mut [Vec<(usize, u8)>],
    abhet_sums: Vec<(f64, f64)>,
    counts: OtherCounts,
}

impl OtherCalls<'_> {
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn add<const MULTI: bool>(
        &mut self,
        sample_idx: usize,
        allele1: i8,
        allele2: i8,
        dp: i32,
        passes_qc: bool,
        s: &mut SampleStats,
        masked: &mut bool,
    ) {
        let c = sample_counters::<MULTI>(s);
        let num_alts = self.site.num_alts;
        let counts = &mut self.counts;

        // Missing: as in the general pass, a failing partial-missing call is masked and counts
        // as set missing; the rest count as missing, and a passing partial-missing call adds
        // its one valid allele to AN/AC.
        if allele1 < 0 || allele2 < 0 {
            let partial_missing = (allele1 < 0) != (allele2 < 0);
            if partial_missing && !passes_qc {
                *masked = true;
                counts.gt_failed += 1;
                *c.set_missing += 1;
                if dp > 0 {
                    *c.depth_sum += dp as i64;
                }
            } else {
                if partial_missing {
                    counts.partial_pass += 1;
                    let valid_allele = allele1.max(allele2) as usize;
                    if (1..=num_alts).contains(&valid_allele) {
                        self.alt_count[valid_allele - 1] += 1;
                    }
                }
                counts.missing += 1;
                *c.missing += 1;
            }
            return;
        }

        let (a1, a2) = (allele1 as usize, allele2 as usize);
        let (lo, hi) = if a1 <= a2 { (a1, a2) } else { (a2, a1) };

        if dp > 0 {
            counts.total_depth += dp as i64;
            counts.depth_count += 1;
            *c.depth_sum += dp as i64;
        }

        // Compound het (X/Y, 0 < X < Y): same pair index as the general pass
        if lo > 0 && lo != hi {
            let i = lo - 1;
            let j = hi - 1;
            let pair_idx = num_alts * i - i * (i + 1) / 2 + j - i - 1;
            if passes_qc {
                self.pass_compound_het[pair_idx] += 1;
            } else {
                self.fail_compound_het[pair_idx] += 1;
            }
        }

        if passes_qc {
            counts.called_pass += 1;
            if lo == 0 {
                // 0/X het; alleles past the last alt are not counted per alt
                if hi <= num_alts {
                    self.pass_ra[hi - 1] += 1;
                    self.alt_count[hi - 1] += 1;
                    self.samples_with_alt[hi - 1].push((sample_idx, 1));
                }
                *c.nra += 1;
                if let Some(ad) = self.site.ad {
                    let ad_start = sample_idx * (num_alts + 1);
                    if ad_start + hi < ad.len() {
                        let ref_depth = ad[ad_start] as f64;
                        let alt_depth = ad[ad_start + hi] as f64;
                        let total = ref_depth + alt_depth;
                        if total > 0.0 {
                            self.abhet_sums[hi - 1].0 += alt_depth;
                            self.abhet_sums[hi - 1].1 += total;
                        }
                    }
                }
            } else if lo == hi {
                if hi <= num_alts {
                    self.pass_aa[hi - 1] += 1;
                    self.alt_count[hi - 1] += 2;
                    self.samples_with_alt[hi - 1].push((sample_idx, 2));
                }
                *c.naa += 1;
            } else {
                for allele in [lo, hi] {
                    if allele <= num_alts {
                        self.alt_count[allele - 1] += 1;
                        self.samples_with_alt[allele - 1].push((sample_idx, 1));
                    }
                }
                // Compound het counts as AA for multiallelic sites
                if MULTI {
                    *c.naa += 1;
                }
            }
            if self.site.count_indels {
                *c.indels += 1;
            }
        } else {
            if lo == 0 {
                if hi <= num_alts {
                    self.fail_ra[hi - 1] += 1;
                }
            } else if lo == hi && hi <= num_alts {
                self.fail_aa[hi - 1] += 1;
            }
            counts.gt_failed += 1;
            *masked = true;
            *c.set_missing += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_is_transition_ag() {
        assert_eq!(is_transition(b'A', b'G'), Some(true));
        assert_eq!(is_transition(b'G', b'A'), Some(true));
    }

    #[test]
    fn test_is_transition_ct() {
        assert_eq!(is_transition(b'C', b'T'), Some(true));
        assert_eq!(is_transition(b'T', b'C'), Some(true));
    }

    #[test]
    fn test_is_transversion() {
        assert_eq!(is_transition(b'A', b'C'), Some(false));
        assert_eq!(is_transition(b'A', b'T'), Some(false));
        assert_eq!(is_transition(b'C', b'G'), Some(false));
        assert_eq!(is_transition(b'G', b'T'), Some(false));
    }

    #[test]
    fn test_is_transition_lowercase() {
        assert_eq!(is_transition(b'a', b'g'), Some(true));
        assert_eq!(is_transition(b'c', b't'), Some(true));
    }

    #[test]
    fn test_is_transition_invalid() {
        assert_eq!(is_transition(b'A', b'N'), None);
        assert_eq!(is_transition(b'X', b'Y'), None);
    }

    #[test]
    fn test_calculate_ti_tv_events_ti_only() {
        let ref_allele = b"A";
        let alt_allele = b"G";
        let (has_ti, has_tv) = calculate_ti_tv_events(ref_allele, alt_allele);
        assert!(has_ti);
        assert!(!has_tv);
    }

    #[test]
    fn test_calculate_ti_tv_events_tv_only() {
        let ref_allele = b"A";
        let alt_allele = b"C";
        let (has_ti, has_tv) = calculate_ti_tv_events(ref_allele, alt_allele);
        assert!(!has_ti);
        assert!(has_tv);
    }

    #[test]
    fn test_calculate_ti_tv_events_multi_snp_ti_tv_mixed() {
        let ref_allele = b"AG";
        let alt_allele = b"GC";
        let (has_ti, has_tv) = calculate_ti_tv_events(ref_allele, alt_allele);
        assert!(has_ti); // A->G is transition
        assert!(has_tv); // G->C is transversion
    }

    #[test]
    fn test_calculate_ti_tv_events_different_length() {
        let ref_allele = b"A";
        let alt_allele = b"AT";
        let (has_ti, has_tv) = calculate_ti_tv_events(ref_allele, alt_allele);
        assert!(!has_ti);
        assert!(!has_tv);
    }

    #[test]
    fn test_classify_variant_type_snv() {
        let ref_allele = b"A";
        let alt_alleles = vec![b"G".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "SNV");
        assert!(!is_multi);
    }

    #[test]
    fn test_classify_variant_type_multi_snp() {
        let ref_allele = b"A";
        let alt_alleles = vec![b"G".to_vec(), b"C".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "MULTI_SNP");
        assert!(is_multi);
    }

    #[test]
    fn test_classify_variant_type_insertion() {
        let ref_allele = b"A";
        let alt_alleles = vec![b"ATG".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "Insertion");
        assert!(!is_multi);
    }

    #[test]
    fn test_classify_variant_type_deletion() {
        let ref_allele = b"ATG";
        let alt_alleles = vec![b"A".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "Deletion");
        assert!(!is_multi);
    }

    #[test]
    fn test_classify_variant_type_multi_indel() {
        let ref_allele = b"A";
        let alt_alleles = vec![b"AT".to_vec(), b"ATG".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "MULTI_INDEL");
        assert!(is_multi);
    }

    #[test]
    fn test_classify_variant_type_multi_mix() {
        let ref_allele = b"A";
        let alt_alleles = vec![b"G".to_vec(), b"AT".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "MULTI_MIX");
        assert!(is_multi);
    }

    #[test]
    fn test_classify_variant_type_multi_snp_long() {
        let ref_allele = b"AT";
        let alt_alleles = vec![b"GC".to_vec()];
        let (vtype, is_multi) = classify_variant_type(ref_allele, &alt_alleles);
        assert_eq!(vtype, "MULTI_SNP");
        assert!(!is_multi);
    }

    // NOTE: Tests for check_monomorphic were removed because the function no longer exists
    // after refactoring. The monomorphic check is now done inline in the main processing code.

    #[test]
    fn test_calculate_recommended_drop_pass() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 80;
        stats.pass_ra[0] = 15;
        stats.pass_aa[0] = 5;
        stats.total_depth = 3000;
        stats.depth_count = 100;

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 200,
            ac: vec![20],
            af: vec![0.1],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 0);
    }

    #[test]
    fn test_calculate_recommended_drop_low_call_rate() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 10;
        stats.missing = 90;

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 20,
            ac: vec![0],
            af: vec![0.0],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 1);
    }

    #[test]
    fn test_calculate_recommended_drop_monomorphic() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 100;

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 1, // Monomorphic
            abhet: ".".to_string(),
            an: 200,
            ac: vec![0],
            af: vec![0.0],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 1);
    }

    #[test]
    fn test_calculate_recommended_drop_low_qual() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 80;
        stats.pass_ra[0] = 20;

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 50.0, // Low quality
            glnexus_pass: 0,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 200,
            ac: vec![20],
            af: vec![0.1],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 1);
    }

    #[test]
    fn test_calculate_recommended_drop_high_depth() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 80;
        stats.pass_ra[0] = 20;
        stats.total_depth = 60000; // Very high depth
        stats.depth_count = 100;

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 200,
            ac: vec![20],
            af: vec![0.1],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500, // Threshold is 500, mean is 600
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 1);
    }

    #[test]
    fn test_calculate_recommended_drop_no_passing_genotypes() {
        let stats = GenotypeStats::new(1);
        // All zeros - no passing genotypes

        let record = VariantRecord {
            chr: "chr1".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: ".".to_string(),
            an: 0,
            ac: vec![0],
            af: vec![0.0],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        assert_eq!(calculate_recommended_drop(&record, &thresholds, None), 1);
    }

    #[test]
    fn test_multiallelic_compound_het_no_double_counting() {
        // Regression test for compound heterozygote counting
        // Ensures that genotypes like 1/2 (ALT1/ALT2) are counted in pass_compound_het
        // and not in pass_aa
        let mut stats = GenotypeStats::new(3); // 3 alt alleles

        // Simulate counts for a multiallelic variant with compound hets:
        // - PassRR: samples with 0/0
        // - PassRA[0]: samples with 0/1
        // - PassRA[1]: samples with 0/2
        // - PassRA[2]: samples with 0/3
        // - PassAA[0]: samples with 1/1 only (homozygous)
        // - PassAA[1]: samples with 2/2 only (homozygous)
        // - PassAA[2]: samples with 3/3 only (homozygous)
        // - pass_compound_het: all compound hets (1/2, 1/3, 2/3)

        stats.pass_rr[0] = 100;
        stats.pass_rr[1] = 100;
        stats.pass_rr[2] = 100;

        stats.pass_ra[0] = 10; // 0/1
        stats.pass_ra[1] = 8;  // 0/2
        stats.pass_ra[2] = 2;  // 0/3

        stats.pass_aa[0] = 5;  // 1/1 homs only
        stats.pass_aa[1] = 3;  // 2/2 homs only
        stats.pass_aa[2] = 1;  // 3/3 homs only

        // For 3 alts, there are 3 compound het pairs: (1/2), (1/3), (2/3)
        stats.pass_compound_het[0] = 4; // 1/2 compound hets
        stats.pass_compound_het[1] = 3; // 1/3 compound hets
        stats.pass_compound_het[2] = 3; // 2/3 compound hets (total = 10)

        stats.missing = 5;

        // Calculate total: should equal exactly the sum without double-counting
        let total_rr = stats.pass_rr[0]; // RR counted once (same for all alleles)
        let total_ra: u32 = stats.pass_ra.iter().sum(); // Sum all RA
        let total_aa: u32 = stats.pass_aa.iter().sum(); // Sum all AA (hom only)
        let total_compound_het: u32 = stats.pass_compound_het.iter().sum();
        let total_missing = stats.missing;

        let expected_total = total_rr + total_ra + total_aa + total_compound_het + total_missing;

        // Verify the sum
        // PassRR: 100 (counted once, not 300)
        // PassRA: 10 + 8 + 2 = 20
        // PassAA: 5 + 3 + 1 = 9 (only homozygotes)
        // Compound het: 4 + 3 + 3 = 10
        // Missing: 5
        // Total: 100 + 20 + 9 + 10 + 5 = 144
        assert_eq!(expected_total, 144);

        // Verify individual counts
        assert_eq!(total_rr, 100);
        assert_eq!(total_ra, 20);
        assert_eq!(total_aa, 9);
        assert_eq!(total_compound_het, 10);
        assert_eq!(total_missing, 5);

        // Verify sum_clean includes compound hets
        assert_eq!(stats.sum_clean(), 100 + 20 + 9 + 10);
    }

    #[test]
    fn test_multiallelic_all_genotype_classes() {
        // Comprehensive test ensuring all genotype classes are counted correctly
        // and sum to the expected total for a multiallelic variant
        let mut stats = GenotypeStats::new(2); // 2 alt alleles

        // Setup genotype counts:
        // Pass: 0/0=50, 0/1=10, 0/2=8, 1/1=5, 2/2=3, 1/2=2
        // Fail: 0/0=4, 0/1=1, 0/2=1, 1/1=0, 2/2=0, 1/2=1
        // Missing: 3
        // Total should be: 50+10+8+5+3+2 + 4+1+1+0+0+1 + 3 = 88

        stats.pass_rr[0] = 50;
        stats.pass_rr[1] = 50; // Same 0/0 counted for both alleles

        stats.pass_ra[0] = 10; // 0/1
        stats.pass_ra[1] = 8;  // 0/2

        stats.pass_aa[0] = 5;  // 1/1 only (homozygous)
        stats.pass_aa[1] = 3;  // 2/2 only (homozygous)

        // For 2 alts, there is 1 compound het pair: (1/2)
        stats.pass_compound_het[0] = 2; // 1/2 compound hets

        stats.fail_rr[0] = 4;
        stats.fail_rr[1] = 4; // Same 0/0 counted for both alleles

        stats.fail_ra[0] = 1; // 0/1
        stats.fail_ra[1] = 1; // 0/2

        stats.fail_aa[0] = 0; // 1/1 - none failing
        stats.fail_aa[1] = 0; // 2/2 - none failing

        stats.fail_compound_het[0] = 1; // 1/2 compound het failing

        stats.missing = 3;

        // Calculate total (PassRR counted once, not per-allele)
        let total = stats.pass_rr[0]
            + stats.pass_ra.iter().sum::<u32>()
            + stats.pass_aa.iter().sum::<u32>()
            + stats.pass_compound_het.iter().sum::<u32>()
            + stats.fail_rr[0]
            + stats.fail_ra.iter().sum::<u32>()
            + stats.fail_aa.iter().sum::<u32>()
            + stats.fail_compound_het.iter().sum::<u32>()
            + stats.missing;

        assert_eq!(total, 88);
    }

    // ABHet per-allele pooled calculation tests
    #[test]
    fn test_abhet_pooled_single_het_sample() {
        // Single 0/1 het with AD=10,11 -> pooled = 11/21
        let gt_data: Vec<i8> = vec![0, 1]; // One sample: 0/1
        let ad_data: Vec<i32> = vec![10, 11]; // REF=10, ALT=11
        let masked = vec![false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 1, None, &masked,
        );

        assert_eq!(result.len(), 1); // One alt allele
        let (sum_alt, sum_total) = result[0];
        assert_eq!(sum_alt, 11.0);
        assert_eq!(sum_total, 21.0);
        let ratio = sum_alt / sum_total;
        assert!((ratio - 0.5238).abs() < 0.001);
    }

    #[test]
    fn test_abhet_pooled_multiple_het_samples() {
        // Two 0/1 hets: AD=10,11 and AD=20,17
        // Pooled = (11+17) / (21+37) = 28/58 = 0.4828
        let gt_data: Vec<i8> = vec![0, 1, 0, 1]; // Two samples: 0/1, 0/1
        let ad_data: Vec<i32> = vec![10, 11, 20, 17]; // Sample1: 10,11; Sample2: 20,17
        let masked = vec![false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 2, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        assert_eq!(sum_alt, 28.0); // 11 + 17
        assert_eq!(sum_total, 58.0); // 21 + 37
        let ratio = sum_alt / sum_total;
        assert!((ratio - 0.4828).abs() < 0.001);
    }

    #[test]
    fn test_abhet_pooled_no_het_samples() {
        // All 0/0 homozygotes - no het data
        let gt_data: Vec<i8> = vec![0, 0, 0, 0]; // Two samples: 0/0, 0/0
        let ad_data: Vec<i32> = vec![30, 0, 25, 0];
        let masked = vec![false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 2, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        assert_eq!(sum_alt, 0.0);
        assert_eq!(sum_total, 0.0);
    }

    #[test]
    fn test_abhet_pooled_mixed_genotypes() {
        // Mix of 0/0, 0/1, 1/1 - only 0/1 counted
        let gt_data: Vec<i8> = vec![0, 0, 0, 1, 1, 1]; // 0/0, 0/1, 1/1
        let ad_data: Vec<i32> = vec![30, 0, 15, 15, 0, 28];
        let masked = vec![false, false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 3, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        // Only sample 1 (0/1) with AD=15,15 should be counted
        assert_eq!(sum_alt, 15.0);
        assert_eq!(sum_total, 30.0);
    }

    #[test]
    fn test_abhet_pooled_sample_filter() {
        // Two hets, but one filtered out by FAM file
        let gt_data: Vec<i8> = vec![0, 1, 0, 1];
        let ad_data: Vec<i32> = vec![10, 10, 20, 20];
        let masked = vec![false, false];
        let sample_filter = vec![true, false]; // Only first sample in FAM

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 2, Some(&sample_filter), &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        // Only first sample counted
        assert_eq!(sum_alt, 10.0);
        assert_eq!(sum_total, 20.0);
    }

    #[test]
    fn test_abhet_pooled_masked_genotype() {
        // Two hets, but one masked (failed QC)
        let gt_data: Vec<i8> = vec![0, 1, 0, 1];
        let ad_data: Vec<i32> = vec![10, 10, 20, 20];
        let masked = vec![false, true]; // Second sample failed QC

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 2, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        // Only first sample counted
        assert_eq!(sum_alt, 10.0);
        assert_eq!(sum_total, 20.0);
    }

    #[test]
    fn test_abhet_pooled_multiallelic_per_allele() {
        // Multiallelic: 0/1, 0/2, 1/2 (compound het not counted)
        // n_alleles=3 means AD has 3 values per sample
        let gt_data: Vec<i8> = vec![0, 1, 0, 2, 1, 2]; // 0/1, 0/2, 1/2
        let ad_data: Vec<i32> = vec![
            10, 12, 0,  // Sample 0: 0/1 -> alt1=12, total=10+12=22
            15, 0, 18,  // Sample 1: 0/2 -> alt2=18, total=15+18=33
            0, 8, 10,   // Sample 2: 1/2 -> compound het, NOT counted
        ];
        let masked = vec![false, false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 3, 3, None, &masked,
        );

        // Should have 2 entries (for alt1 and alt2)
        assert_eq!(result.len(), 2);

        // Alt1: only 0/1 het counted
        let (sum_alt1, sum_total1) = result[0];
        assert_eq!(sum_alt1, 12.0);
        assert_eq!(sum_total1, 22.0);

        // Alt2: only 0/2 het counted
        let (sum_alt2, sum_total2) = result[1];
        assert_eq!(sum_alt2, 18.0);
        assert_eq!(sum_total2, 33.0);
    }

    #[test]
    fn test_abhet_pooled_zero_depth() {
        // Het with zero depth - should be skipped
        let gt_data: Vec<i8> = vec![0, 1, 0, 1];
        let ad_data: Vec<i32> = vec![0, 0, 10, 15]; // First sample has zero depth
        let masked = vec![false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 2, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        // Only second sample counted (first has total=0)
        assert_eq!(sum_alt, 15.0);
        assert_eq!(sum_total, 25.0);
    }

    #[test]
    fn test_abhet_pooled_het_order_independent() {
        // 1/0 should be treated same as 0/1
        let gt_data: Vec<i8> = vec![1, 0]; // 1/0 (reversed order)
        let ad_data: Vec<i32> = vec![10, 15];
        let masked = vec![false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 2, 1, None, &masked,
        );

        assert_eq!(result.len(), 1);
        let (sum_alt, sum_total) = result[0];
        assert_eq!(sum_alt, 15.0);
        assert_eq!(sum_total, 25.0);
    }

    #[test]
    fn test_abhet_pooled_multiallelic_multiple_hets_per_allele() {
        // Multiallelic with multiple 0/X hets for each allele
        // 3 alleles total (ref + 2 alts)
        let gt_data: Vec<i8> = vec![
            0, 1,  // Sample 0: 0/1
            0, 1,  // Sample 1: 0/1
            0, 2,  // Sample 2: 0/2
            0, 2,  // Sample 3: 0/2
            0, 2,  // Sample 4: 0/2
        ];
        let ad_data: Vec<i32> = vec![
            10, 10, 0,  // Sample 0: 0/1, AD=10,10,0
            20, 30, 0,  // Sample 1: 0/1, AD=20,30,0
            15, 0, 15,  // Sample 2: 0/2, AD=15,0,15
            25, 0, 25,  // Sample 3: 0/2, AD=25,0,25
            10, 0, 20,  // Sample 4: 0/2, AD=10,0,20
        ];
        let masked = vec![false, false, false, false, false];

        let result = calculate_abhet_pooled_from_ad(
            &gt_data, &ad_data, 2, 3, 5, None, &masked,
        );

        assert_eq!(result.len(), 2);

        // Alt1: samples 0,1 with 0/1
        // sum_alt = 10 + 30 = 40, sum_total = 20 + 50 = 70
        let (sum_alt1, sum_total1) = result[0];
        assert_eq!(sum_alt1, 40.0);
        assert_eq!(sum_total1, 70.0);

        // Alt2: samples 2,3,4 with 0/2
        // sum_alt = 15 + 25 + 20 = 60, sum_total = 30 + 50 + 30 = 110
        let (sum_alt2, sum_total2) = result[1];
        assert_eq!(sum_alt2, 60.0);
        assert_eq!(sum_total2, 110.0);
    }

    // Male het threshold tests
    #[test]
    fn test_male_het_threshold_large_sample() {
        // User's example: N=35388 males, threshold should be 12
        // lambda = 35388 * 0.0001 = 3.5388
        // Find k where P(X <= k) >= 0.9999 under Poisson(3.5388)
        let threshold = calculate_male_het_threshold(35388);
        assert_eq!(threshold, 12);
    }

    #[test]
    fn test_male_het_threshold_small_sample() {
        // Small sample: N=1000 males
        // lambda = 1000 * 0.0001 = 0.1
        let threshold = calculate_male_het_threshold(1000);
        // With lambda=0.1, P(X=0) ≈ 0.905, P(X<=1) ≈ 0.995, P(X<=2) ≈ 0.9998, P(X<=3) ≈ 0.99998
        assert!(threshold <= 4);
    }

    #[test]
    fn test_male_het_threshold_zero_males() {
        let threshold = calculate_male_het_threshold(0);
        assert_eq!(threshold, 0);
    }

    #[test]
    fn par_boundaries() {
        let par_aware = ChrXContext::par_aware(vec![0, 1]);
        let chrx = ChrXContext::new(vec![0, 1]);
        // (last position before, first, last, first position after) of PAR1 and PAR2 in GRCh38
        for (before, first, last, after) in
            [(10_000, 10_001, 2_781_479, 2_781_480), (155_701_382, 155_701_383, 156_030_895, 156_030_896)]
        {
            for chrom in ["chrX", "X"] {
                for pos in [first, last] {
                    assert!(!par_aware.males_hemizygous_at(chrom, pos), "{chrom}:{pos} is in a PAR");
                    assert_eq!(par_aware.hemizygous_sex(chrom, pos), None);
                    assert!(chrx.males_hemizygous_at(chrom, pos), "--chrx has no PARs, {chrom}:{pos}");
                }
                for pos in [before, after] {
                    assert!(par_aware.males_hemizygous_at(chrom, pos), "{chrom}:{pos} is outside the PARs");
                    assert_eq!(par_aware.hemizygous_sex(chrom, pos), Some(&[0, 1][..]));
                }
            }
            for context in [&par_aware, &chrx] {
                assert!(!context.males_hemizygous_at("chr1", before));
                assert!(!context.males_hemizygous_at("chr1", first));
            }
        }
    }

    /// Both copies of an allele in one male: a private doubleton in a PAR, where he has two, and a
    /// singleton on the rest of chrX, where his 1/1 is one copy.
    #[test]
    fn par_male_can_have_a_private_doubleton() {
        const SAMPLES: usize = 6;
        let mut gt = vec![0i8; 2 * SAMPLES];
        gt[0] = 1;
        gt[1] = 1;
        let variant_at = |pos: u32| UnifiedVariant {
            chrom: "chrX".to_string(),
            pos,
            id: ".".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            qual: 200.0,
            filters: Vec::new(),
            gt: (2, gt.clone()),
            dp: vec![30; SAMPLES],
            gq: vec![50; SAMPLES],
            ad: None,
            rnc_empty: None,
            passthrough: None,
        };
        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };
        let context = ChrXContext::par_aware(vec![0, 1, 1, 1, 1, 1]);
        // (position, singletons, private doubletons) of the male
        for (pos, singletons, private_doubletons) in [(1_000_000, 0, 1), (50_000_000, 1, 0)] {
            let mut stats: Vec<SampleStats> =
                (0..SAMPLES).map(|i| SampleStats::new(format!("S{i}"))).collect();
            process_unified_variant(&variant_at(pos), &thresholds, &mut stats, None, Some(&context)).unwrap();
            let male = &stats[0];
            assert_eq!(
                (male.singleton_bi, male.private_doubleton_bi, male.doubleton_bi),
                (singletons, private_doubletons, 0),
                "chrX:{pos}"
            );
        }
    }

    #[test]
    fn test_recommended_drop_chrx_excessive_male_hets() {
        // Test that excessive male hets on chrX triggers RecommendedDrop
        let mut stats = GenotypeStats::new_chrx(1);
        stats.pass_rr[0] = 2000; // Required for sum_clean() and call_rate()
        stats.pass_ra[0] = 100;
        stats.pass_rr_male[0] = 1000;
        stats.pass_rr_female[0] = 1000;
        stats.male_het_count = 20; // Exceeds threshold for small male count

        let record = VariantRecord {
            chr: "chrX".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 3000,
            ac: vec![100],
            af: vec![0.033],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        // With 1000 males, threshold is about 3-4, so 20 male hets should trigger drop
        assert_eq!(calculate_recommended_drop(&record, &thresholds, Some(1000)), 1);
    }

    #[test]
    fn test_recommended_drop_chrx_acceptable_male_hets() {
        // Test that acceptable male hets on chrX does NOT trigger RecommendedDrop
        let mut stats = GenotypeStats::new_chrx(1);
        stats.pass_rr[0] = 70000; // Required for sum_clean() and call_rate()
        stats.pass_ra[0] = 100;
        stats.pass_rr_male[0] = 35000;
        stats.pass_rr_female[0] = 35000;
        stats.male_het_count = 5; // Within threshold for large male count

        let record = VariantRecord {
            chr: "chrX".to_string(),
            pos: 1000,
            stats,
            rs_id: "rs123".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            vtype: "SNV".to_string(),
            multiallele: 0,
            qual: 150.0,
            glnexus_pass: 1,
            mono: 0,
            abhet: "0.5".to_string(),
            an: 105000,
            ac: vec![100],
            af: vec![0.001],
        };

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.8,
            max_missing_rate: 0.2,
        };

        // With 35000 males, threshold is 12, so 5 male hets should NOT trigger drop
        assert_eq!(calculate_recommended_drop(&record, &thresholds, Some(35000)), 0);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Tests for chrX singleton/doubleton handling
    // ═══════════════════════════════════════════════════════════════════════

    #[test]
    fn test_chrx_male_cannot_have_private_doubleton() {
        // On chrX, males are hemizygous (only one X chromosome)
        // A male with 1/1 genotype only has 1 alt allele copy, not 2
        // So even if sample_alt_count=2 from diploid encoding, they cannot have private doubletons
        let mut stats = SampleStats::new("male_sample".to_string());

        // Male on chrX with diploid-encoded 1/1 (sample_alt_count=2), AC=2
        // Should NOT get private_doubleton, should get doubleton instead
        update_sample_singleton_titv(
            &mut stats,
            false, // biallelic
            2,     // alt_allele_total = 2 (one from male, one from elsewhere)
            2,     // sample_alt_count = 2 (diploid encoding of 1/1)
            false, // has_ti
            false, // has_tv
            true,  // is_male_chrx = true
        );

        assert_eq!(stats.private_doubleton_bi, 0, "Males on chrX cannot have private doubletons");
        assert_eq!(stats.doubleton_bi, 1, "Male should get doubleton instead");
    }

    #[test]
    fn test_chrx_male_singleton() {
        // Male on chrX with only copy of an allele (singleton)
        let mut stats = SampleStats::new("male_sample".to_string());

        update_sample_singleton_titv(
            &mut stats,
            false, // biallelic
            1,     // alt_allele_total = 1 (singleton)
            1,     // sample_alt_count = 1
            false, // has_ti
            false, // has_tv
            true,  // is_male_chrx = true
        );

        assert_eq!(stats.singleton_bi, 1, "Male should get singleton");
        assert_eq!(stats.private_doubleton_bi, 0);
        assert_eq!(stats.doubleton_bi, 0);
    }

    #[test]
    fn test_chrx_female_can_have_private_doubleton() {
        // Females on chrX are diploid, so they CAN have private doubletons
        let mut stats = SampleStats::new("female_sample".to_string());

        // Female on chrX with 1/1 genotype, AC=2 (she has both copies)
        update_sample_singleton_titv(
            &mut stats,
            false, // biallelic
            2,     // alt_allele_total = 2
            2,     // sample_alt_count = 2
            false, // has_ti
            false, // has_tv
            false, // is_male_chrx = false (female)
        );

        assert_eq!(stats.private_doubleton_bi, 1, "Female on chrX can have private doubleton");
        assert_eq!(stats.doubleton_bi, 0);
    }

    #[test]
    fn test_non_chrx_private_doubleton() {
        // On autosomes, both males and females can have private doubletons
        let mut stats = SampleStats::new("sample".to_string());

        update_sample_singleton_titv(
            &mut stats,
            false, // biallelic
            2,     // alt_allele_total = 2
            2,     // sample_alt_count = 2
            false, // has_ti
            false, // has_tv
            false, // is_male_chrx = false (autosome)
        );

        assert_eq!(stats.private_doubleton_bi, 1, "Non-chrX can have private doubleton");
        assert_eq!(stats.doubleton_bi, 0);
    }

    #[test]
    fn test_chrx_male_multiallelic_singleton_doubleton() {
        // Test multiallelic variants on chrX for males
        let mut stats = SampleStats::new("male_sample".to_string());

        // Singleton case
        update_sample_singleton_titv(
            &mut stats,
            true,  // multiallelic
            1,     // alt_allele_total = 1
            1,     // sample_alt_count = 1
            false, // has_ti
            false, // has_tv
            true,  // is_male_chrx = true
        );
        assert_eq!(stats.singleton_multi, 1);

        // Doubleton case (male has 1/1 encoded as 2, but effective is 1)
        update_sample_singleton_titv(
            &mut stats,
            true,  // multiallelic
            2,     // alt_allele_total = 2
            2,     // sample_alt_count = 2 (will be capped to 1)
            false, // has_ti
            false, // has_tv
            true,  // is_male_chrx = true
        );
        assert_eq!(stats.private_doubleton_multi, 0, "Male cannot have private doubleton on chrX");
        assert_eq!(stats.doubleton_multi, 1, "Male gets doubleton instead");
    }
}
