//! Test-only copy of `process_unified_variant` as it was at v0.5.1 (1d76bf6), kept verbatim so
//! the optimized per-sample pass in `qc.rs` can be checked against it (see `tests` below).
#![allow(clippy::all)] // verbatim old code

use anyhow::Result;
use super::{
    calculate_abhet_pooled_from_ad, calculate_ti_tv_events, classify_variant_type,
    is_chrx_chromosome, update_sample_singleton_titv, ChrXContext,
};
use crate::types::{GenotypeStats, QcThresholds, SampleStats, VariantRecord};
use crate::variant_reader::UnifiedVariant;


/// Process a unified variant and return a VariantRecord plus masked_genotypes
/// This is a format-agnostic version that works with UnifiedVariant from any source
/// Returns (VariantRecord, Vec<bool>) where Vec<bool> indicates which samples had their GT masked
pub fn process_unified_variant_reference(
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

    // Determine if this is a chrX variant that needs special handling
    let is_chrx_variant = chrx_context.is_some() && is_chrx_chromosome(&chr);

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

    // Determine which samples to process
    let _active_sample_count = if let Some(filter) = sample_filter {
        filter.iter().filter(|&&x| x).count()
    } else {
        sample_count
    };

    // Track samples with each alt allele for efficient singleton/doubleton pass
    // Each entry: (sample_idx, sample_alt_count) where sample_alt_count is 1 or 2
    let mut samples_with_alt: Vec<Vec<(usize, u8)>> = vec![Vec::new(); num_alts];

    // Process each sample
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

    // Update depth stats
    stats.total_depth = total_depth;
    stats.depth_count = depth_count;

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
    let abhet = if let Some((n_alleles, ad_data)) = &variant.ad {
        let per_allele_sums = calculate_abhet_pooled_from_ad(
            &gt_data,
            &ad_data,
            *ploidy,
            *n_alleles,
            sample_count,
            sample_filter,
            &masked_genotypes,
        );

        // Format as comma-separated values, one per alt allele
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
    } else {
        ".".to_string()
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

#[cfg(test)]
mod tests {
    use super::process_unified_variant_reference;
    use crate::qc::{process_unified_variant, ChrXContext};
    use crate::types::{QcThresholds, SampleStats};
    use crate::variant_reader::UnifiedVariant;
    use proptest::prelude::*;
    use std::panic::{catch_unwind, AssertUnwindSafe};

    /// SplitMix64: per-sample data comes from a seed so proptest can shrink the case shape.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        fn chance(&mut self, percent: u64) -> bool {
            self.below(100) < percent
        }
        fn range(&mut self, lo: i64, hi: i64) -> i64 {
            lo + self.below((hi - lo + 1) as u64) as i64
        }
    }

    struct Case {
        thresholds: QcThresholds,
        filter: Option<Vec<bool>>,
        chrx: Option<ChrXContext>,
        n_stats: usize,
        variants: Vec<UnifiedVariant>,
    }

    fn make_variant(rng: &mut Rng, n: usize, out_of_range: bool) -> UnifiedVariant {
        const REFS: [&str; 6] = ["A", "C", "G", "T", "AT", "ACG"];
        const ALTS: [&str; 9] = ["A", "C", "G", "T", "AT", "ATT", "AC", "ACGTA", "GC"];
        let num_alts = match rng.below(20) {
            0 => 0,
            1..=10 => 1,
            11..=14 => 2,
            15..=17 => 3,
            _ => 4 + rng.below(4) as usize,
        };
        let ploidy = if rng.chance(90) { 2 } else { 1 };
        let allele = |rng: &mut Rng| -> i8 {
            match rng.below(100) {
                0..=7 => -1,
                8..=9 if out_of_range => (num_alts + 1 + rng.below(2) as usize) as i8,
                10..=64 => 0,
                _ if num_alts == 0 => 0,
                _ => 1 + rng.below(num_alts as u64) as i8,
            }
        };
        let gt: Vec<i8> = (0..n * ploidy).map(|_| allele(rng)).collect();
        let dp: Vec<i32> = (0..n).map(|_| rng.range(-1, 40) as i32).collect();
        let gq: Vec<i32> = (0..n).map(|_| rng.range(-1, 60) as i32).collect();
        let ad = if rng.chance(70) {
            let n_alleles = match rng.below(20) {
                0 => num_alts.max(1),
                1 => num_alts + 2,
                _ => num_alts + 1,
            };
            let mut len = n * n_alleles;
            if rng.chance(10) && len > 0 {
                len = rng.below(len as u64) as usize;
            }
            let values = (0..len)
                .map(|_| if rng.chance(5) { i32::MIN } else { rng.range(-2, 40) as i32 })
                .collect();
            Some((n_alleles, values))
        } else {
            None
        };
        UnifiedVariant {
            chrom: if rng.chance(50) { "chr22" } else { "chrX" }.to_string(),
            pos: 1000,
            id: ".".to_string(),
            ref_allele: REFS[rng.below(REFS.len() as u64) as usize].to_string(),
            alt_alleles: (0..num_alts)
                .map(|_| ALTS[rng.below(ALTS.len() as u64) as usize].to_string())
                .collect(),
            qual: rng.range(0, 200) as f32,
            filters: Vec::new(),
            gt: (ploidy, gt),
            dp,
            gq,
            ad,
            rnc_empty: None,
            passthrough: None,
        }
    }

    fn make_case(seed: u64, n: usize, n_variants: usize) -> Case {
        let mut rng = Rng(seed);
        let out_of_range = rng.chance(15);
        let thresholds = QcThresholds {
            min_dp: [0, 5, 10][rng.below(3) as usize],
            min_gq: [0, 20][rng.below(2) as usize],
            high_dp: 500,
            callrate_threshold: 0.95,
            max_missing_rate: 0.05,
        };
        let filter = rng.chance(30).then(|| (0..n).map(|_| rng.chance(80)).collect());
        let chrx = rng.chance(40).then(|| {
            let len = if rng.chance(90) { n } else { n.saturating_sub(1) };
            ChrXContext::new((0..len).map(|_| rng.below(2) as u8).collect())
        });
        let n_stats = if rng.chance(90) { n } else { n.saturating_sub(1) };
        let variants = (0..n_variants).map(|_| make_variant(&mut rng, n, out_of_range)).collect();
        Case { thresholds, filter, chrx, n_stats, variants }
    }

    fn stats_for(n: usize) -> Vec<SampleStats> {
        (0..n).map(|i| SampleStats::new(format!("S{i}"))).collect()
    }

    /// Runs one case through both implementations, variant by variant on shared per-sample
    /// stats. Panics must match too: out-of-range alleles can index past the per-allele vectors.
    fn check_case(case: &Case) -> Result<(), TestCaseError> {
        let mut want_stats = stats_for(case.n_stats);
        let mut got_stats = stats_for(case.n_stats);
        for (k, v) in case.variants.iter().enumerate() {
            let want = catch_unwind(AssertUnwindSafe(|| {
                process_unified_variant_reference(
                    v, &case.thresholds, &mut want_stats, case.filter.as_ref(), case.chrx.as_ref(),
                ).unwrap()
            }));
            let got = catch_unwind(AssertUnwindSafe(|| {
                process_unified_variant(
                    v, &case.thresholds, &mut got_stats, case.filter.as_ref(), case.chrx.as_ref(),
                ).unwrap()
            }));
            match (want, got) {
                (Ok(w), Ok(g)) => {
                    prop_assert_eq!(&w.0, &g.0, "variant {} record", k);
                    prop_assert_eq!(&w.1, &g.1, "variant {} masked genotypes", k);
                    prop_assert_eq!(&want_stats, &got_stats, "variant {} per-sample stats", k);
                }
                (Err(_), Err(_)) => return Ok(()),
                (w, g) => prop_assert!(false, "variant {}: reference panicked: {}, new panicked: {}",
                    k, w.is_err(), g.is_err()),
            }
        }
        Ok(())
    }

    /// A site shaped like a large masked cohort export: mostly passing 0/0 calls.
    fn bench_variant(rng: &mut Rng, n: usize, num_alts: usize) -> UnifiedVariant {
        let mut gt = Vec::with_capacity(2 * n);
        for _ in 0..n {
            let (a1, a2) = match rng.below(1000) {
                0..=39 => (-1, -1),
                40..=42 => (0, -1),
                43..=99 => (0, 1 + rng.below(num_alts as u64) as i8),
                100..=119 => {
                    let x = 1 + rng.below(num_alts as u64) as i8;
                    (x, x)
                }
                _ => (0, 0),
            };
            gt.push(a1);
            gt.push(a2);
        }
        let n_alleles = num_alts + 1;
        UnifiedVariant {
            chrom: "chr22".to_string(),
            pos: 1000,
            id: ".".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: ["G", "C", "T"][..num_alts].iter().map(|s| s.to_string()).collect(),
            qual: 150.0,
            filters: Vec::new(),
            gt: (2, gt),
            // about 87% of calls pass DP >= 10 and GQ >= 20
            dp: (0..n).map(|_| if rng.chance(8) { rng.range(0, 9) } else { rng.range(10, 60) } as i32).collect(),
            gq: (0..n).map(|_| if rng.chance(6) { rng.range(0, 19) } else { rng.range(20, 99) } as i32).collect(),
            ad: Some((n_alleles, (0..n * n_alleles).map(|_| rng.range(0, 30) as i32).collect())),
            rnc_empty: None,
            passthrough: None,
        }
    }

    /// Times both implementations on cohort-shaped sites. Run with
    /// `cargo test --release --bin gcad_vcf_qc_rust qc_speed -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn qc_speed() {
        let n = 75_000;
        let thresholds = QcThresholds {
            min_dp: 10, min_gq: 20, high_dp: 500, callrate_threshold: 0.95, max_missing_rate: 0.05,
        };
        let mut rng = Rng(7);
        for num_alts in [1, 3] {
            let sites: Vec<UnifiedVariant> = (0..8).map(|_| bench_variant(&mut rng, n, num_alts)).collect();
            let reps = 40;
            let mut stats = stats_for(n);
            let run = |stats: &mut Vec<SampleStats>, new: bool| {
                let t = std::time::Instant::now();
                for _ in 0..reps {
                    for v in &sites {
                        let r = if new {
                            process_unified_variant(v, &thresholds, stats, None, None)
                        } else {
                            process_unified_variant_reference(v, &thresholds, stats, None, None)
                        };
                        std::hint::black_box(r.unwrap());
                    }
                }
                t.elapsed().as_secs_f64() * 1e9 / (reps * sites.len() * n) as f64
            };
            let old_ns = run(&mut stats, false);
            let new_ns = run(&mut stats, true);
            println!("{num_alts} alt(s): reference {old_ns:.2} ns/sample, new {new_ns:.2} ns/sample, speed-up {:.2}x",
                old_ns / new_ns);
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(2000))]
        /// The optimized `process_unified_variant` gives exactly the v0.5.1 results: the
        /// record (counts, AN/AC/AF, ABHet string), the masked genotypes and every per-sample
        /// counter, for any mix of genotypes, thresholds, filters, chrX mode and AD shapes.
        #[test]
        fn matches_reference(seed in any::<u64>(), n in 0usize..48, n_variants in 1usize..4) {
            check_case(&make_case(seed, n, n_variants))?;
        }
    }
}
