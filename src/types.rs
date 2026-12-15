//! Data structure definitions for VCF QC analysis.
//!
//! This module contains all the core data structures used throughout the VCF QC tool:
//! - `Config`: TOML configuration file structure for QC parameters
//! - `QcThresholds`: Runtime QC threshold values (merged from config and CLI args)
//! - `GenotypeStats`: Per-variant genotype statistics and QC metrics
//! - `VariantRecord`: Complete variant information including stats, metadata, and masked genotypes
//! - `ChromosomeCache`: Cache for chromosome names to avoid repeated string conversions

use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Debug, Deserialize, Serialize)]
pub struct Config {
    pub min_dp: Option<i32>,
    pub min_gq: Option<i32>,
    pub high_dp: Option<i32>,
    pub max_missing_rate: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct QcThresholds {
    pub min_dp: i32,
    pub min_gq: i32,
    pub high_dp: i32,
    pub callrate_threshold: f64,
    pub max_missing_rate: f64,
}

/// Cache for chromosome names to avoid repeated string conversions
/// This eliminates ~30% of runtime spent in __strlen_avx2 from C FFI calls
#[derive(Debug)]
pub struct ChromosomeCache {
    cache: HashMap<u32, String>,
}

impl ChromosomeCache {
    pub fn new() -> Self {
        Self {
            cache: HashMap::new(),
        }
    }

    /// Get chromosome name for a given rid, caching the result
    pub fn get_chr_name(
        &mut self,
        rid: u32,
        header: &rust_htslib::bcf::header::HeaderView,
    ) -> anyhow::Result<&str> {
        if let std::collections::hash_map::Entry::Vacant(e) = self.cache.entry(rid) {
            let chr = String::from_utf8_lossy(header.rid2name(rid)?).to_string();
            e.insert(chr);
        }

        Ok(self.cache.get(&rid).unwrap())
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GenotypeStats {
    pub pass_rr: Vec<u32>,  // Per-allele: counts of 0/0 passing QC
    pub pass_ra: Vec<u32>,  // Per-allele: counts of 0/X (het with this allele) passing QC
    pub pass_aa: Vec<u32>,  // Per-allele: counts of X/X (hom for this allele) passing QC
    pub fail_rr: Vec<u32>,  // Per-allele: counts of 0/0 failing QC
    pub fail_ra: Vec<u32>,  // Per-allele: counts of 0/X (het with this allele) failing QC
    pub fail_aa: Vec<u32>,  // Per-allele: counts of X/X (hom for this allele) failing QC
    pub pass_compound_het: Vec<u32>,  // Per-pair: counts of compound hets (1/2, 1/3, 2/3, etc.) passing QC
    pub fail_compound_het: Vec<u32>,  // Per-pair: counts of compound hets failing QC
    pub missing: u32,
    pub gt_failed: u32,
    pub total_depth: i64,
    pub depth_count: u32,
    pub alt_allele_count: Vec<u32>,  // Per-allele: count of this alt allele
    pub total_allele_count: Vec<u32>, // Per-allele: total allele count for this allele
    // ABHet values are calculated incrementally to avoid storing all het genotypes
    pub abhet_sum: Vec<f64>,    // Per-allele: sum of ABHet values
    pub abhet_count: Vec<u32>,  // Per-allele: count of het genotypes with valid ABHet
    // Mendelian inheritance statistics
    pub mend_incon: u32,        // Number of Mendelian inconsistencies at this variant
    pub mend_pairs: u32,        // Number of parent-child pairs evaluated
    pub prop_mi: f64,           // Proportion Mendelian inconsistent (mend_incon/mend_pairs, or -1 if no pairs)
    // ChrX mode: separate male/female counts for genotype categories
    pub pass_rr_male: Vec<u32>,
    pub pass_rr_female: Vec<u32>,
    pub pass_ra_male: Vec<u32>,
    pub pass_ra_female: Vec<u32>,
    pub pass_aa_male: Vec<u32>,
    pub pass_aa_female: Vec<u32>,
    pub fail_rr_male: Vec<u32>,
    pub fail_rr_female: Vec<u32>,
    pub fail_ra_male: Vec<u32>,
    pub fail_ra_female: Vec<u32>,
    pub fail_aa_male: Vec<u32>,
    pub fail_aa_female: Vec<u32>,
    pub pass_compound_het_female: Vec<u32>,  // Per-pair compound het counts for females (chrX only)
    pub fail_compound_het_female: Vec<u32>,
    pub male_het_count: u32,    // Count of invalid male heterozygous calls (chrX only)
}

impl GenotypeStats {
    pub fn new(num_alts: usize) -> Self {
        // Number of compound het pairs: C(num_alts, 2) = num_alts * (num_alts - 1) / 2
        let num_pairs = num_alts * num_alts.saturating_sub(1) / 2;
        Self {
            pass_rr: vec![0; num_alts],
            pass_ra: vec![0; num_alts],
            pass_aa: vec![0; num_alts],
            fail_rr: vec![0; num_alts],
            fail_ra: vec![0; num_alts],
            fail_aa: vec![0; num_alts],
            pass_compound_het: vec![0; num_pairs],
            fail_compound_het: vec![0; num_pairs],
            missing: 0,
            gt_failed: 0,
            total_depth: 0,
            depth_count: 0,
            alt_allele_count: vec![0; num_alts],
            total_allele_count: vec![0; num_alts],
            abhet_sum: vec![0.0; num_alts],
            abhet_count: vec![0; num_alts],
            mend_incon: 0,
            mend_pairs: 0,
            prop_mi: -1.0,
            // ChrX fields - empty by default, populated in chrX mode
            pass_rr_male: Vec::new(),
            pass_rr_female: Vec::new(),
            pass_ra_male: Vec::new(),
            pass_ra_female: Vec::new(),
            pass_aa_male: Vec::new(),
            pass_aa_female: Vec::new(),
            fail_rr_male: Vec::new(),
            fail_rr_female: Vec::new(),
            fail_ra_male: Vec::new(),
            fail_ra_female: Vec::new(),
            fail_aa_male: Vec::new(),
            fail_aa_female: Vec::new(),
            pass_compound_het_female: Vec::new(),
            fail_compound_het_female: Vec::new(),
            male_het_count: 0,
        }
    }

    /// Create a new GenotypeStats for chrX mode with male/female tracking vectors initialized
    pub fn new_chrx(num_alts: usize) -> Self {
        // Number of compound het pairs: C(num_alts, 2) = num_alts * (num_alts - 1) / 2
        let num_pairs = num_alts * num_alts.saturating_sub(1) / 2;
        Self {
            pass_rr: vec![0; num_alts],
            pass_ra: vec![0; num_alts],
            pass_aa: vec![0; num_alts],
            fail_rr: vec![0; num_alts],
            fail_ra: vec![0; num_alts],
            fail_aa: vec![0; num_alts],
            pass_compound_het: vec![0; num_pairs],
            fail_compound_het: vec![0; num_pairs],
            missing: 0,
            gt_failed: 0,
            total_depth: 0,
            depth_count: 0,
            alt_allele_count: vec![0; num_alts],
            total_allele_count: vec![0; num_alts],
            abhet_sum: vec![0.0; num_alts],
            abhet_count: vec![0; num_alts],
            mend_incon: 0,
            mend_pairs: 0,
            prop_mi: -1.0,
            // ChrX fields - initialized for tracking
            pass_rr_male: vec![0; num_alts],
            pass_rr_female: vec![0; num_alts],
            pass_ra_male: vec![0; num_alts],
            pass_ra_female: vec![0; num_alts],
            pass_aa_male: vec![0; num_alts],
            pass_aa_female: vec![0; num_alts],
            fail_rr_male: vec![0; num_alts],
            fail_rr_female: vec![0; num_alts],
            fail_ra_male: vec![0; num_alts],
            fail_ra_female: vec![0; num_alts],
            fail_aa_male: vec![0; num_alts],
            fail_aa_female: vec![0; num_alts],
            pass_compound_het_female: vec![0; num_pairs],
            fail_compound_het_female: vec![0; num_pairs],
            male_het_count: 0,
        }
    }

    /// Check if this stats object is in chrX mode (has male/female tracking vectors)
    pub fn is_chrx_mode(&self) -> bool {
        !self.pass_rr_male.is_empty()
    }

    pub fn sum_clean(&self) -> u32 {
        // Sum all passing genotypes across all alleles
        // For RR, we only count once (not per allele)
        let rr_count = if !self.pass_rr.is_empty() { self.pass_rr[0] } else { 0 };
        let ra_count: u32 = self.pass_ra.iter().sum();
        let aa_count: u32 = self.pass_aa.iter().sum();
        let compound_het_count: u32 = self.pass_compound_het.iter().sum();
        rr_count + ra_count + aa_count + compound_het_count
    }

    pub fn call_rate(&self) -> f64 {
        let total = self.missing + self.gt_failed + self.sum_clean();
        if total == 0 {
            0.0
        } else {
            1.0 - ((self.missing + self.gt_failed) as f64 / total as f64)
        }
    }

    pub fn alt_af(&self) -> Vec<f64> {
        self.alt_allele_count.iter()
            .zip(self.total_allele_count.iter())
            .map(|(&alt_count, &total_count)| {
                if total_count == 0 {
                    0.0
                } else {
                    alt_count as f64 / total_count as f64
                }
            })
            .collect()
    }

    pub fn mean_depth(&self) -> f64 {
        if self.depth_count == 0 {
            0.0
        } else {
            self.total_depth as f64 / self.depth_count as f64
        }
    }
}

#[derive(Debug, PartialEq)]
pub struct VariantRecord {
    pub chr: String,
    pub pos: i64,
    pub stats: GenotypeStats,
    pub rs_id: String,
    pub ref_allele: String,
    pub alt_alleles: Vec<String>,
    pub vtype: String,
    pub multiallele: u8,
    pub qual: f32,
    pub glnexus_pass: u8,
    pub mono: u8,
    pub abhet: String,
    // For VCF output: recalculated INFO fields (masked_genotypes not stored to save memory)
    pub an: i32,  // Total number of alleles (from passing genotypes only)
    pub ac: Vec<i32>, // Allele count per alt allele (from passing genotypes only)
    pub af: Vec<f64>, // Allele frequency per alt allele (from passing genotypes only)
}

#[derive(Debug, Clone, PartialEq)]
pub struct SampleStats {
    pub sample_id: String,
    // Biallelic stats
    pub total_nrr_bi: u32,
    pub total_nra_bi: u32,
    pub total_naa_bi: u32,
    pub missing_bi: u32,
    pub set_missing_bi: u32,
    pub ind_depth_sum_bi: i64,
    // Multiallelic stats
    pub total_nrr_multi: u32,
    pub total_nra_multi: u32,
    pub total_naa_multi: u32,
    pub missing_multi: u32,
    pub set_missing_multi: u32,
    pub ind_depth_sum_multi: i64,
    // Singleton/doubleton counts - biallelic
    pub singleton_bi: u32,
    pub private_doubleton_bi: u32,
    pub doubleton_bi: u32,
    // Singleton/doubleton counts - multiallelic
    pub singleton_multi: u32,
    pub private_doubleton_multi: u32,
    pub doubleton_multi: u32,
    // Ti/Tv counts - biallelic
    pub ti_bi: u32,
    pub tv_bi: u32,
    // Ti/Tv counts - multiallelic
    pub ti_multi: u32,
    pub tv_multi: u32,
    // Indel counts - biallelic
    pub non_missing_indels_bi: u32,
    // Indel counts - multiallelic (MULTI_INDEL or MULTI_MIX)
    pub non_missing_indels_multi: u32,
    // Mendelian error counts
    pub mend_pairs: u32,
    pub mend_errors_vp1: u32,  // Errors with one valid parent (duo)
    pub mend_errors_vp2: u32,  // Errors with two valid parents (trio)
}

impl SampleStats {
    pub fn new(sample_id: String) -> Self {
        Self {
            sample_id,
            total_nrr_bi: 0,
            total_nra_bi: 0,
            total_naa_bi: 0,
            missing_bi: 0,
            set_missing_bi: 0,
            ind_depth_sum_bi: 0,
            total_nrr_multi: 0,
            total_nra_multi: 0,
            total_naa_multi: 0,
            missing_multi: 0,
            set_missing_multi: 0,
            ind_depth_sum_multi: 0,
            singleton_bi: 0,
            private_doubleton_bi: 0,
            doubleton_bi: 0,
            singleton_multi: 0,
            private_doubleton_multi: 0,
            doubleton_multi: 0,
            ti_bi: 0,
            tv_bi: 0,
            ti_multi: 0,
            tv_multi: 0,
            non_missing_indels_bi: 0,
            non_missing_indels_multi: 0,
            mend_pairs: 0,
            mend_errors_vp1: 0,
            mend_errors_vp2: 0,
        }
    }

    /// Create a Vec of SampleStats from a slice of sample names
    pub fn from_names(names: &[String]) -> Vec<Self> {
        names.iter().map(|name| SampleStats::new(name.clone())).collect()
    }

    pub fn sum_all_gt_biallelic(&self) -> u32 {
        self.total_nrr_bi + self.total_nra_bi + self.total_naa_bi + self.set_missing_bi
    }

    pub fn sum_all_gt_multiallelic(&self) -> u32 {
        self.total_nrr_multi + self.total_nra_multi + self.total_naa_multi + self.set_missing_multi
    }

    pub fn ind_mean_depth_bi(&self) -> f64 {
        let total = self.sum_all_gt_biallelic();
        if total == 0 {
            0.0
        } else {
            self.ind_depth_sum_bi as f64 / total as f64
        }
    }

    pub fn ind_mean_depth_multi(&self) -> f64 {
        let total = self.sum_all_gt_multiallelic();
        if total == 0 {
            0.0
        } else {
            self.ind_depth_sum_multi as f64 / total as f64
        }
    }

    pub fn het_hom_bi(&self) -> f64 {
        if self.total_naa_bi == 0 {
            0.0
        } else {
            self.total_nra_bi as f64 / self.total_naa_bi as f64
        }
    }

    pub fn het_hom_multi(&self) -> f64 {
        if self.total_naa_multi == 0 {
            0.0
        } else {
            self.total_nra_multi as f64 / self.total_naa_multi as f64
        }
    }

    pub fn titv_ratio_bi(&self) -> f64 {
        if self.tv_bi == 0 {
            0.0
        } else {
            self.ti_bi as f64 / self.tv_bi as f64
        }
    }

    pub fn titv_ratio_multi(&self) -> f64 {
        if self.tv_multi == 0 {
            0.0
        } else {
            self.ti_multi as f64 / self.tv_multi as f64
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_genotype_stats_new() {
        let stats = GenotypeStats::new(2);
        assert_eq!(stats.pass_rr.len(), 2);
        assert_eq!(stats.pass_ra.len(), 2);
        assert_eq!(stats.pass_aa.len(), 2);
        assert_eq!(stats.missing, 0);
        assert_eq!(stats.gt_failed, 0);
        assert_eq!(stats.total_depth, 0);
    }

    #[test]
    fn test_genotype_stats_sum_clean() {
        let mut stats = GenotypeStats::new(2);
        stats.pass_rr[0] = 10;
        stats.pass_ra[0] = 5;
        stats.pass_ra[1] = 3;
        stats.pass_aa[0] = 2;
        stats.pass_aa[1] = 1;

        // sum_clean = RR (once) + RA (all) + AA (all)
        // = 10 + 5 + 3 + 2 + 1 = 21
        assert_eq!(stats.sum_clean(), 21);
    }

    #[test]
    fn test_genotype_stats_sum_clean_empty() {
        let stats = GenotypeStats::new(1);
        assert_eq!(stats.sum_clean(), 0);
    }

    #[test]
    fn test_genotype_stats_call_rate() {
        let mut stats = GenotypeStats::new(1);
        stats.pass_rr[0] = 80;
        stats.pass_ra[0] = 15;
        stats.pass_aa[0] = 5;
        stats.missing = 5;
        stats.gt_failed = 10;

        // total = 80 + 15 + 5 + 5 + 10 = 115
        // call_rate = 1 - (5 + 10) / 115 = 1 - 15/115 = 100/115 ≈ 0.8696
        let call_rate = stats.call_rate();
        assert!((call_rate - 0.8696).abs() < 0.001);
    }

    #[test]
    fn test_genotype_stats_call_rate_no_calls() {
        let stats = GenotypeStats::new(1);
        assert_eq!(stats.call_rate(), 0.0);
    }

    #[test]
    fn test_genotype_stats_alt_af() {
        let mut stats = GenotypeStats::new(2);
        stats.alt_allele_count[0] = 30;
        stats.total_allele_count[0] = 100;
        stats.alt_allele_count[1] = 5;
        stats.total_allele_count[1] = 100;

        let af = stats.alt_af();
        assert_eq!(af.len(), 2);
        assert!((af[0] - 0.3).abs() < 0.001);
        assert!((af[1] - 0.05).abs() < 0.001);
    }

    #[test]
    fn test_genotype_stats_alt_af_zero_total() {
        let stats = GenotypeStats::new(1);
        let af = stats.alt_af();
        assert_eq!(af.len(), 1);
        assert_eq!(af[0], 0.0);
    }

    #[test]
    fn test_genotype_stats_mean_depth() {
        let mut stats = GenotypeStats::new(1);
        stats.total_depth = 500;
        stats.depth_count = 10;

        assert_eq!(stats.mean_depth(), 50.0);
    }

    #[test]
    fn test_genotype_stats_mean_depth_no_samples() {
        let stats = GenotypeStats::new(1);
        assert_eq!(stats.mean_depth(), 0.0);
    }

    #[test]
    fn test_sample_stats_new() {
        let stats = SampleStats::new("Sample1".to_string());
        assert_eq!(stats.sample_id, "Sample1");
        assert_eq!(stats.total_nrr_bi, 0);
        assert_eq!(stats.missing_bi, 0);
    }

    #[test]
    fn test_sample_stats_sum_all_gt_biallelic() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.total_nrr_bi = 50;
        stats.total_nra_bi = 30;
        stats.total_naa_bi = 10;
        stats.set_missing_bi = 5;

        assert_eq!(stats.sum_all_gt_biallelic(), 95);
    }

    #[test]
    fn test_sample_stats_sum_all_gt_multiallelic() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.total_nrr_multi = 40;
        stats.total_nra_multi = 20;
        stats.total_naa_multi = 5;
        stats.set_missing_multi = 3;

        assert_eq!(stats.sum_all_gt_multiallelic(), 68);
    }

    #[test]
    fn test_sample_stats_ind_mean_depth_bi() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.total_nrr_bi = 80;
        stats.total_nra_bi = 15;
        stats.total_naa_bi = 5;
        stats.ind_depth_sum_bi = 3000;

        // total = 80 + 15 + 5 = 100
        // mean = 3000 / 100 = 30.0
        assert_eq!(stats.ind_mean_depth_bi(), 30.0);
    }

    #[test]
    fn test_sample_stats_ind_mean_depth_bi_no_calls() {
        let stats = SampleStats::new("Sample1".to_string());
        assert_eq!(stats.ind_mean_depth_bi(), 0.0);
    }

    #[test]
    fn test_sample_stats_het_hom_bi() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.total_nra_bi = 20;
        stats.total_naa_bi = 10;

        assert_eq!(stats.het_hom_bi(), 2.0);
    }

    #[test]
    fn test_sample_stats_het_hom_bi_no_hom() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.total_nra_bi = 20;
        stats.total_naa_bi = 0;

        assert_eq!(stats.het_hom_bi(), 0.0);
    }

    #[test]
    fn test_sample_stats_titv_ratio_bi() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.ti_bi = 200;
        stats.tv_bi = 100;

        assert_eq!(stats.titv_ratio_bi(), 2.0);
    }

    #[test]
    fn test_sample_stats_titv_ratio_bi_no_tv() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.ti_bi = 200;
        stats.tv_bi = 0;

        assert_eq!(stats.titv_ratio_bi(), 0.0);
    }

    #[test]
    fn test_sample_stats_titv_ratio_multi() {
        let mut stats = SampleStats::new("Sample1".to_string());
        stats.ti_multi = 150;
        stats.tv_multi = 50;

        assert_eq!(stats.titv_ratio_multi(), 3.0);
    }

    #[test]
    fn test_config_deserialization() {
        let toml_str = r#"
            min_dp = 15
            min_gq = 25
            high_dp = 600
            max_missing_rate = 0.3
        "#;

        let config: Config = toml::from_str(toml_str).unwrap();
        assert_eq!(config.min_dp, Some(15));
        assert_eq!(config.min_gq, Some(25));
        assert_eq!(config.high_dp, Some(600));
        assert_eq!(config.max_missing_rate, Some(0.3));
    }

    #[test]
    fn test_config_partial_deserialization() {
        let toml_str = r#"
            min_dp = 20
        "#;

        let config: Config = toml::from_str(toml_str).unwrap();
        assert_eq!(config.min_dp, Some(20));
        assert_eq!(config.min_gq, None);
        assert_eq!(config.high_dp, None);
        assert_eq!(config.max_missing_rate, None);
    }
}
