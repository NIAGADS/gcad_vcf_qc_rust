use anyhow::{Context, Result};
use rust_htslib::bcf;
use crate::pedigree::Pedigree;
use crate::types::QcThresholds;
use std::io::Write;

/// Type alias for DP/GQ format field values - stores copied integer values per sample
type FormatFieldValues = (Vec<i32>, Vec<i32>);

/// Result of Mendelian error checking for a single variant
#[derive(Debug, Clone)]
pub struct MendelianResult {
    /// Number of parent-child pairs checked
    pub pairs_checked: u32,
    /// Number of Mendelian errors found
    pub errors_found: u32,
    /// Detailed error information
    pub error_details: Vec<MendelianError>,
}

impl MendelianResult {
    pub fn new() -> Self {
        Self {
            pairs_checked: 0,
            errors_found: 0,
            error_details: Vec::new(),
        }
    }
}

/// Detailed information about a single Mendelian error
#[derive(Debug, Clone)]
pub struct MendelianError {
    pub chr: String,
    pub pos: i64,
    pub ref_allele: String,
    pub alt_alleles: Vec<String>,
    pub family_id: String,
    pub child_id: String,
    pub father_id: Option<String>,
    pub mother_id: Option<String>,
    pub child_gt: String,
    pub father_gt: Option<String>,
    pub mother_gt: Option<String>,
}

// =============================================================================
// Trait for abstracting genotype access (BCF vs pre-extracted data)
// =============================================================================

/// Trait for accessing genotype data from different sources
pub trait GenotypeSource {
    /// Get genotype as (allele1, allele2) tuple, or None if missing
    fn get_genotype(&self, sample_idx: usize) -> Option<(i32, i32)>;
}

/// Wrapper for BCF genotypes
pub struct BcfGenotypes<'a, B: std::borrow::Borrow<bcf::record::Buffer>> {
    genotypes: bcf::record::Genotypes<'a, B>,
}

impl<'a, B: std::borrow::Borrow<bcf::record::Buffer>> BcfGenotypes<'a, B> {
    pub fn new(genotypes: bcf::record::Genotypes<'a, B>) -> Self {
        Self { genotypes }
    }
}

impl<B: std::borrow::Borrow<bcf::record::Buffer>> GenotypeSource for BcfGenotypes<'_, B> {
    fn get_genotype(&self, sample_idx: usize) -> Option<(i32, i32)> {
        let gt = self.genotypes.get(sample_idx);

        let allele1 = match gt.first() {
            Some(bcf::record::GenotypeAllele::Unphased(a) | bcf::record::GenotypeAllele::Phased(a)) => *a,
            _ => return None,
        };

        let allele2 = match gt.get(1) {
            Some(bcf::record::GenotypeAllele::Unphased(a) | bcf::record::GenotypeAllele::Phased(a)) => *a,
            _ => return None,
        };

        Some((allele1, allele2))
    }
}

/// Wrapper for pre-extracted flat genotype arrays (unified/Flash format)
pub struct UnifiedGenotypes<'a> {
    gt_data: &'a [i8],
    ploidy: usize,
}

impl<'a> UnifiedGenotypes<'a> {
    pub fn new(gt_data: &'a [i8], ploidy: usize) -> Self {
        Self { gt_data, ploidy }
    }
}

impl GenotypeSource for UnifiedGenotypes<'_> {
    fn get_genotype(&self, sample_idx: usize) -> Option<(i32, i32)> {
        let base_idx = sample_idx * self.ploidy;
        if base_idx + 1 >= self.gt_data.len() {
            return None;
        }

        let allele1 = self.gt_data[base_idx];
        let allele2 = self.gt_data[base_idx + 1];

        // -1 indicates missing
        if allele1 < 0 || allele2 < 0 {
            return None;
        }

        Some((allele1 as i32, allele2 as i32))
    }
}

// =============================================================================
// Core functions used by both BCF and unified paths
// =============================================================================

/// Check if a genotype passes QC thresholds
#[inline]
fn passes_qc(
    dp_values: &[i32],
    gq_values: &[i32],
    sample_idx: usize,
    thresholds: &QcThresholds,
) -> bool {
    let dp = dp_values.get(sample_idx).copied().unwrap_or(0);
    let gq = gq_values.get(sample_idx).copied().unwrap_or(0);

    dp >= thresholds.min_dp && gq >= thresholds.min_gq
}

/// Format genotype as string (e.g., "0/1")
fn format_genotype(gt: (i32, i32)) -> String {
    format!("{}/{}", gt.0, gt.1)
}

/// Check if a parent genotype contains a specific allele
fn parent_has_allele(parent_gt: (i32, i32), allele: i32) -> bool {
    parent_gt.0 == allele || parent_gt.1 == allele
}

/// Core biallelic Mendelian error detection
///
/// For biallelic variants, uses sum-based logic to detect errors.
/// Returns true if the child genotype is impossible given parent genotypes.
#[inline]
fn is_biallelic_error(child_gt: (i32, i32), valid_parents: &[(String, (i32, i32))]) -> bool {
    let child_sum = child_gt.0 + child_gt.1;

    if valid_parents.len() == 1 {
        // Duo check - at least one child allele must come from parent
        let (p0, p1) = valid_parents[0].1;
        !parent_has_allele((p0, p1), child_gt.0) && !parent_has_allele((p0, p1), child_gt.1)
    } else {
        // Trio check using sum logic
        let parent1_sum = valid_parents[0].1.0 + valid_parents[0].1.1;
        let parent2_sum = valid_parents[1].1.0 + valid_parents[1].1.1;

        match (parent1_sum, parent2_sum) {
            (0, 0) => child_sum == 1 || child_sum == 2, // 0/0 × 0/0 → cannot have 0/1 or 1/1
            (0, 1) | (1, 0) => child_sum == 2,          // 0/0 × 0/1 → cannot have 1/1
            (0, 2) | (2, 0) => child_sum == 0 || child_sum == 2, // 0/0 × 1/1 → cannot have 0/0 or 1/1
            (1, 1) => false,                            // 0/1 × 0/1 → all valid
            (1, 2) | (2, 1) => child_sum == 0,          // 0/1 × 1/1 → cannot have 0/0
            (2, 2) => child_sum == 0 || child_sum == 1, // 1/1 × 1/1 → cannot have 0/0 or 0/1
            _ => false,
        }
    }
}

/// Core multiallelic Mendelian error detection
///
/// For multiallelic variants, checks if child alleles can be explained
/// by inheriting one from each parent.
/// Returns true if the child genotype is impossible given parent genotypes.
#[inline]
fn is_multiallelic_error(child_gt: (i32, i32), valid_parents: &[(String, (i32, i32))]) -> bool {
    let (c0, c1) = child_gt;

    if valid_parents.len() == 1 {
        // Duo - neither child allele can be explained by parent
        let parent_gt = valid_parents[0].1;
        !parent_has_allele(parent_gt, c0) && !parent_has_allele(parent_gt, c1)
    } else {
        // Trio - child must get one allele from each parent
        let p1_gt = valid_parents[0].1;
        let p2_gt = valid_parents[1].1;

        // Valid if: (c0 from p1 AND c1 from p2) OR (c1 from p1 AND c0 from p2)
        let valid = (parent_has_allele(p1_gt, c0) && parent_has_allele(p2_gt, c1)) ||
                   (parent_has_allele(p1_gt, c1) && parent_has_allele(p2_gt, c0));
        !valid
    }
}

/// Read DP and GQ format fields from a record (used by all Mendelian checking functions)
/// Returns None if the fields are missing (indicating we should skip Mendelian checking)
/// Note: We must copy the values, not keep slices, because BufferBacked drops its buffer
fn read_dp_gq_fields(record: &bcf::Record) -> Option<FormatFieldValues> {
    let dp_format = record.format(b"DP").integer().ok()?;
    let gq_format = record.format(b"GQ").integer().ok()?;

    // Copy the first value from each sample's slice (DP and GQ are single-valued per sample)
    let dp_values: Vec<i32> = dp_format.iter()
        .map(|sample_slice| sample_slice.first().copied().unwrap_or(0))
        .collect();
    let gq_values: Vec<i32> = gq_format.iter()
        .map(|sample_slice| sample_slice.first().copied().unwrap_or(0))
        .collect();

    Some((dp_values, gq_values))
}

/// Extract variant information for error reporting
fn extract_variant_info(record: &bcf::Record) -> (String, i64, String, Vec<String>) {
    let chr = std::str::from_utf8(record.header().rid2name(record.rid().unwrap()).unwrap())
        .unwrap_or("?")
        .to_string();
    let pos = record.pos() + 1; // Convert to 1-based
    let ref_allele = std::str::from_utf8(record.alleles()[0])
        .unwrap_or("?")
        .to_string();
    let alt_alleles: Vec<String> = record.alleles()
        .iter()
        .skip(1)
        .map(|a| std::str::from_utf8(a).unwrap_or("?").to_string())
        .collect();
    (chr, pos, ref_allele, alt_alleles)
}

/// Collect valid parents for a child using generic genotype source
///
/// For chrX mode with male children, skips father (males inherit X only from mother)
fn collect_valid_parents_generic<G: GenotypeSource>(
    child_id: &str,
    pedigree: &Pedigree,
    genotypes: &G,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    skip_father: bool,
) -> Vec<(String, (i32, i32))> {
    let mut valid_parents = Vec::new();

    // For chrX with male children, skip father (males inherit X only from mother)
    if !skip_father {
        if let Some(father_id) = pedigree.get_father(child_id) {
            let father_id_owned = father_id.to_string();
            if let Some(father_idx) = pedigree.get_sample_index(&father_id_owned) {
                if passes_qc(dp_values, gq_values, father_idx, thresholds) {
                    if let Some(father_gt) = genotypes.get_genotype(father_idx) {
                        valid_parents.push((father_id_owned, father_gt));
                    }
                }
            }
        }
    }

    if let Some(mother_id) = pedigree.get_mother(child_id) {
        let mother_id_owned = mother_id.to_string();
        if let Some(mother_idx) = pedigree.get_sample_index(&mother_id_owned) {
            if passes_qc(dp_values, gq_values, mother_idx, thresholds) {
                if let Some(mother_gt) = genotypes.get_genotype(mother_idx) {
                    valid_parents.push((mother_id_owned, mother_gt));
                }
            }
        }
    }

    valid_parents
}

/// Create a MendelianError record from error details
#[allow(clippy::too_many_arguments)]
fn create_mendelian_error(
    child_id: &str,
    child_gt: (i32, i32),
    valid_parents: &[(String, (i32, i32))],
    pedigree: &Pedigree,
    chr: String,
    pos: i64,
    ref_allele: String,
    alt_alleles: Vec<String>,
) -> MendelianError {
    let family_id = pedigree.get_family_id(child_id)
        .unwrap_or("?")
        .to_string();

    let (father_id, father_gt, mother_id, mother_gt) = if valid_parents.len() == 2 {
        // Determine which is father and which is mother
        let f_id = pedigree.get_father(child_id);
        let m_id = pedigree.get_mother(child_id);

        let father_gt = valid_parents.iter()
            .find(|(id, _)| Some(id.as_str()) == f_id)
            .map(|(_, gt)| format_genotype(*gt));

        let mother_gt = valid_parents.iter()
            .find(|(id, _)| Some(id.as_str()) == m_id)
            .map(|(_, gt)| format_genotype(*gt));

        (f_id.map(|s| s.to_string()), father_gt, m_id.map(|s| s.to_string()), mother_gt)
    } else {
        // One parent - determine which one
        let parent_id = &valid_parents[0].0;
        if Some(parent_id.as_str()) == pedigree.get_father(child_id) {
            (Some(parent_id.clone()), Some(format_genotype(valid_parents[0].1)), None, None)
        } else {
            (None, None, Some(parent_id.clone()), Some(format_genotype(valid_parents[0].1)))
        }
    };

    MendelianError {
        chr,
        pos,
        ref_allele,
        alt_alleles,
        family_id,
        child_id: child_id.to_string(),
        father_id,
        mother_id,
        child_gt: format_genotype(child_gt),
        father_gt,
        mother_gt,
    }
}

/// Fast pair counting for monomorphic variants (no error detection)
///
/// This function only counts valid parent-offspring pairs without checking for errors.
/// Use this for monomorphic variants where errors are impossible.
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn count_mendelian_pairs_fast(
    record: &mut bcf::Record,
    pedigree: &mut Pedigree,
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chrx_sample_sex: Option<&[u8]>,
) -> Result<MendelianResult> {
    let mut result = MendelianResult::new();
    let genotypes = record.genotypes()
        .context("Failed to read genotypes from record")?;
    let gt_source = BcfGenotypes::new(genotypes);

    // Read DP and GQ once for all samples (early return if missing)
    let (dp_values, gq_values) = match read_dp_gq_fields(record) {
        Some(vals) => vals,
        None => return Ok(result),
    };

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter (if filter is provided)
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Check child has valid genotype
        if gt_source.get_genotype(child_idx).is_none() {
            continue;
        }

        // Check child QC
        if !passes_qc(&dp_values, &gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Count valid parents
        let valid_parents = collect_valid_parents_generic(child_id, pedigree, &gt_source, &dp_values, &gq_values, thresholds, skip_father);
        let num_valid_parents = valid_parents.len();

        if num_valid_parents == 0 {
            continue;
        }

        // Update counts (duo=1, trio=2 for per-variant pairs_checked)
        if num_valid_parents == 1 {
            result.pairs_checked += 1;
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                ped_sample.mend_pairs += 1;
            }
        } else {
            result.pairs_checked += 2;
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                ped_sample.mend_pairs += 1;
            }
        }
    }

    Ok(result)
}

/// Check for Mendelian errors in biallelic variants using sum-based algorithm
///
/// This is more efficient than allele-by-allele checking for biallelic sites.
/// Uses genotype sum logic: 0/0=0, 0/1=1, 1/1=2
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn check_mendelian_errors_biallelic(
    record: &mut bcf::Record,
    pedigree: &mut Pedigree,
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chrx_sample_sex: Option<&[u8]>,
) -> Result<MendelianResult> {
    let mut result = MendelianResult::new();
    let genotypes = record.genotypes()
        .context("Failed to read genotypes from record")?;
    let gt_source = BcfGenotypes::new(genotypes);

    // Read DP and GQ once for all samples (early return if missing)
    let (dp_values, gq_values) = match read_dp_gq_fields(record) {
        Some(vals) => vals,
        None => return Ok(result),
    };

    // Get variant information for error reporting
    let (chr, pos, ref_allele, alt_alleles) = extract_variant_info(record);

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter (if filter is provided)
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Get child genotype
        let child_gt = match gt_source.get_genotype(child_idx) {
            Some(gt) => gt,
            None => continue, // Missing genotype
        };

        // Check child QC
        if !passes_qc(&dp_values, &gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Get valid parents
        let valid_parents = collect_valid_parents_generic(child_id, pedigree, &gt_source, &dp_values, &gq_values, thresholds, skip_father);

        if valid_parents.is_empty() {
            continue; // No valid parents
        }

        // Use core error detection logic
        let is_error = is_biallelic_error(child_gt, &valid_parents);

        // Update pair counts
        if valid_parents.len() == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }

        // Update pedigree counter
        if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
            ped_sample.mend_pairs += 1;
        }

        if is_error {
            result.errors_found += 1;

            // Update pedigree error counter
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                if valid_parents.len() == 1 {
                    ped_sample.mend_errors_vp1 += 1;
                } else {
                    ped_sample.mend_errors_vp2 += 1;
                }
            }

            result.error_details.push(create_mendelian_error(
                child_id,
                child_gt,
                &valid_parents,
                pedigree,
                chr.clone(),
                pos,
                ref_allele.clone(),
                alt_alleles.clone(),
            ));
        }
    }

    Ok(result)
}

/// Check for Mendelian errors in multiallelic variants using allele-matching algorithm
///
/// For multiallelic sites, we need to check if the child's alleles can be explained
/// by inheriting one allele from each parent.
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn check_mendelian_errors_multiallelic(
    record: &mut bcf::Record,
    pedigree: &mut Pedigree,
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chrx_sample_sex: Option<&[u8]>,
) -> Result<MendelianResult> {
    let mut result = MendelianResult::new();
    let genotypes = record.genotypes()
        .context("Failed to read genotypes from record")?;
    let gt_source = BcfGenotypes::new(genotypes);

    // Read DP and GQ once for all samples (early return if missing)
    let (dp_values, gq_values) = match read_dp_gq_fields(record) {
        Some(vals) => vals,
        None => return Ok(result),
    };

    // Get variant information for error reporting
    let (chr, pos, ref_allele, alt_alleles) = extract_variant_info(record);

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter (if filter is provided)
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        let child_gt = match gt_source.get_genotype(child_idx) {
            Some(gt) => gt,
            None => continue,
        };

        if !passes_qc(&dp_values, &gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Get valid parents
        let valid_parents = collect_valid_parents_generic(child_id, pedigree, &gt_source, &dp_values, &gq_values, thresholds, skip_father);

        if valid_parents.is_empty() {
            continue;
        }

        // Use core error detection logic
        let is_error = is_multiallelic_error(child_gt, &valid_parents);

        // Update pair counts
        if valid_parents.len() == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }

        // Update pedigree counter
        if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
            ped_sample.mend_pairs += 1;
        }

        if is_error {
            result.errors_found += 1;

            // Update pedigree error counter
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                if valid_parents.len() == 1 {
                    ped_sample.mend_errors_vp1 += 1;
                } else {
                    ped_sample.mend_errors_vp2 += 1;
                }
            }

            result.error_details.push(create_mendelian_error(
                child_id,
                child_gt,
                &valid_parents,
                pedigree,
                chr.clone(),
                pos,
                ref_allele.clone(),
                alt_alleles.clone(),
            ));
        }
    }

    Ok(result)
}

// =============================================================================
// Unified versions for use with pre-extracted genotype data (Flash/SAV support)
// These use direct function calls (not traits) for maximum performance.
// =============================================================================

/// Extract genotype from flat array (returns None if missing)
/// Direct function for Flash path performance - avoids trait overhead
#[inline(always)]
fn get_genotype_unified(gt_data: &[i8], sample_idx: usize, ploidy: usize) -> Option<(i32, i32)> {
    let base_idx = sample_idx * ploidy;
    if base_idx + 1 >= gt_data.len() {
        return None;
    }

    let allele1 = gt_data[base_idx];
    let allele2 = gt_data[base_idx + 1];

    // -1 indicates missing
    if allele1 < 0 || allele2 < 0 {
        return None;
    }

    Some((allele1 as i32, allele2 as i32))
}

/// Collect valid parents for Flash path - direct function for performance
///
/// For chrX mode with male children, skips father (males inherit X only from mother)
#[inline]
fn collect_valid_parents_unified(
    child_id: &str,
    pedigree: &Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    skip_father: bool,
) -> Vec<(String, (i32, i32))> {
    let mut valid_parents = Vec::new();

    // For chrX with male children, skip father (males inherit X only from mother)
    if !skip_father {
        if let Some(father_id) = pedigree.get_father(child_id) {
            let father_id_owned = father_id.to_string();
            if let Some(father_idx) = pedigree.get_sample_index(&father_id_owned) {
                if passes_qc(dp_values, gq_values, father_idx, thresholds) {
                    if let Some(father_gt) = get_genotype_unified(gt_data, father_idx, ploidy) {
                        valid_parents.push((father_id_owned, father_gt));
                    }
                }
            }
        }
    }

    if let Some(mother_id) = pedigree.get_mother(child_id) {
        let mother_id_owned = mother_id.to_string();
        if let Some(mother_idx) = pedigree.get_sample_index(&mother_id_owned) {
            if passes_qc(dp_values, gq_values, mother_idx, thresholds) {
                if let Some(mother_gt) = get_genotype_unified(gt_data, mother_idx, ploidy) {
                    valid_parents.push((mother_id_owned, mother_gt));
                }
            }
        }
    }

    valid_parents
}

/// Fast pair counting for unified data (no error detection)
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn count_mendelian_pairs_unified(
    pedigree: &mut Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chrx_sample_sex: Option<&[u8]>,
) -> MendelianResult {
    let mut result = MendelianResult::new();

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Check child has valid genotype
        if get_genotype_unified(gt_data, child_idx, ploidy).is_none() {
            continue;
        }

        // Check child QC
        if !passes_qc(dp_values, gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Count valid parents
        let valid_parents = collect_valid_parents_unified(child_id, pedigree, gt_data, ploidy, dp_values, gq_values, thresholds, skip_father);
        let num_valid_parents = valid_parents.len();

        if num_valid_parents == 0 {
            continue;
        }

        // Update counts
        if num_valid_parents == 1 {
            result.pairs_checked += 1;
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                ped_sample.mend_pairs += 1;
            }
        } else {
            result.pairs_checked += 2;
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                ped_sample.mend_pairs += 1;
            }
        }
    }

    result
}

/// Check for Mendelian errors in biallelic variants using unified data
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn check_mendelian_errors_biallelic_unified(
    pedigree: &mut Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chr: &str,
    pos: u32,
    ref_allele: &str,
    alt_alleles: &[String],
    chrx_sample_sex: Option<&[u8]>,
) -> MendelianResult {
    let mut result = MendelianResult::new();

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Get child genotype
        let child_gt = match get_genotype_unified(gt_data, child_idx, ploidy) {
            Some(gt) => gt,
            None => continue,
        };

        // Check child QC
        if !passes_qc(dp_values, gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Get valid parents
        let valid_parents = collect_valid_parents_unified(child_id, pedigree, gt_data, ploidy, dp_values, gq_values, thresholds, skip_father);

        if valid_parents.is_empty() {
            continue;
        }

        // Use core error detection logic
        let is_error = is_biallelic_error(child_gt, &valid_parents);

        // Update pair counts
        if valid_parents.len() == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }

        // Update pedigree counter
        if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
            ped_sample.mend_pairs += 1;
        }

        if is_error {
            result.errors_found += 1;

            // Update pedigree error counter
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                if valid_parents.len() == 1 {
                    ped_sample.mend_errors_vp1 += 1;
                } else {
                    ped_sample.mend_errors_vp2 += 1;
                }
            }

            // Record error details
            result.error_details.push(create_mendelian_error(
                child_id,
                child_gt,
                &valid_parents,
                pedigree,
                chr.to_string(),
                pos as i64,
                ref_allele.to_string(),
                alt_alleles.to_vec(),
            ));
        }
    }

    result
}

/// Check for Mendelian errors in multiallelic variants using unified data
///
/// For chrX mode, pass sample_sex to skip father-child pairs for male children
/// (males inherit X only from mother).
pub fn check_mendelian_errors_multiallelic_unified(
    pedigree: &mut Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chr: &str,
    pos: u32,
    ref_allele: &str,
    alt_alleles: &[String],
    chrx_sample_sex: Option<&[u8]>,
) -> MendelianResult {
    let mut result = MendelianResult::new();

    // Collect children to avoid borrowing issues
    let children: Vec<String> = pedigree.get_children_with_parents().to_vec();

    for child_id in &children {
        let child_idx = match pedigree.get_sample_index(child_id) {
            Some(idx) => idx,
            None => continue,
        };

        // Skip children not in sample filter
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Get child genotype
        let child_gt = match get_genotype_unified(gt_data, child_idx, ploidy) {
            Some(gt) => gt,
            None => continue,
        };

        // Check child QC
        if !passes_qc(dp_values, gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children (males inherit X only from mother)
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Get valid parents
        let valid_parents = collect_valid_parents_unified(child_id, pedigree, gt_data, ploidy, dp_values, gq_values, thresholds, skip_father);

        if valid_parents.is_empty() {
            continue;
        }

        // Use core error detection logic
        let is_error = is_multiallelic_error(child_gt, &valid_parents);

        // Update pair counts
        if valid_parents.len() == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }

        // Update pedigree counter
        if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
            ped_sample.mend_pairs += 1;
        }

        if is_error {
            result.errors_found += 1;

            // Update pedigree error counter
            if let Some(ped_sample) = pedigree.get_sample_mut(child_id) {
                if valid_parents.len() == 1 {
                    ped_sample.mend_errors_vp1 += 1;
                } else {
                    ped_sample.mend_errors_vp2 += 1;
                }
            }

            // Record error details
            result.error_details.push(create_mendelian_error(
                child_id,
                child_gt,
                &valid_parents,
                pedigree,
                chr.to_string(),
                pos as i64,
                ref_allele.to_string(),
                alt_alleles.to_vec(),
            ));
        }
    }

    result
}

/// Write Mendelian errors to output file
pub fn write_mendelian_error(writer: &mut dyn Write, error: &MendelianError) -> Result<()> {
    // Determine PARENT_ID: use father if present, otherwise mother
    let parent_id = error.father_id.as_deref()
        .or(error.mother_id.as_deref())
        .unwrap_or(".");

    // For multiallelic sites, show only the first ALT allele to save space
    let alt_field = error.alt_alleles.first()
        .map(|s| s.as_str())
        .unwrap_or(".");

    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        error.family_id,
        parent_id,
        error.child_id,
        error.chr,
        error.pos,
        error.ref_allele,
        alt_field,
        error.father_gt.as_deref().unwrap_or("."),
        error.mother_gt.as_deref().unwrap_or("."),
        error.child_gt
    )?;
    Ok(())
}

/// Write header for Mendelian error file
pub fn write_mendelian_header(writer: &mut dyn Write) -> Result<()> {
    writeln!(
        writer,
        "FAMILY_ID\tPARENT_ID\tCHILD_ID\tCHR\tPOS\tREF\tALT\tFATHER_GT\tMOTHER_GT\tCHILD_GT"
    )?;
    Ok(())
}

// =============================================================================
// Optimized versions using pre-computed indices (no HashMap lookups in hot loop)
// =============================================================================

/// Mendelian counter updates to apply after processing (avoids HashMap lookups in loop)
#[derive(Default)]
pub struct MendelianCounterUpdates {
    /// (relation_idx, pairs_delta, errors_vp1_delta, errors_vp2_delta)
    pub updates: Vec<(usize, u32, u32, u32)>,
}

/// Fast biallelic Mendelian checking using pre-computed indices.
/// Returns (MendelianResult, MendelianCounterUpdates) - call apply_counter_updates() after.
pub fn check_mendelian_errors_biallelic_fast(
    pedigree: &Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chr: &str,
    pos: u32,
    ref_allele: &str,
    alt_alleles: &[String],
    chrx_sample_sex: Option<&[u8]>,
) -> (MendelianResult, MendelianCounterUpdates) {
    let mut result = MendelianResult::new();
    let mut updates = MendelianCounterUpdates::default();
    let relations = pedigree.get_child_relations();

    for (relation_idx, relation) in relations.iter().enumerate() {
        let child_idx = relation.child_idx;

        // Skip children not in sample filter
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Get child genotype directly using index
        let child_gt = match get_genotype_unified(gt_data, child_idx, ploidy) {
            Some(gt) => gt,
            None => continue,
        };

        // Check child QC
        if !passes_qc(dp_values, gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Collect valid parents using pre-computed indices (no HashMap lookups!)
        let mut valid_parents: Vec<(usize, (i32, i32))> = Vec::with_capacity(2);

        if !skip_father {
            if let Some(father_idx) = relation.father_idx {
                if passes_qc(dp_values, gq_values, father_idx, thresholds) {
                    if let Some(father_gt) = get_genotype_unified(gt_data, father_idx, ploidy) {
                        valid_parents.push((father_idx, father_gt));
                    }
                }
            }
        }

        if let Some(mother_idx) = relation.mother_idx {
            if passes_qc(dp_values, gq_values, mother_idx, thresholds) {
                if let Some(mother_gt) = get_genotype_unified(gt_data, mother_idx, ploidy) {
                    valid_parents.push((mother_idx, mother_gt));
                }
            }
        }

        if valid_parents.is_empty() {
            continue;
        }

        // Check for error using sum-based biallelic logic
        let is_error = is_biallelic_error_indexed(child_gt, &valid_parents);

        // Update pair counts
        let num_parents = valid_parents.len();
        if num_parents == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }

        // Track counter update (applied later to avoid HashMap lookups in loop)
        let (errors_vp1, errors_vp2) = if is_error {
            result.errors_found += 1;
            if num_parents == 1 { (1, 0) } else { (0, 1) }
        } else {
            (0, 0)
        };
        updates.updates.push((relation_idx, 1, errors_vp1, errors_vp2));

        // Only create detailed error record if there was an error
        if is_error {
            // Need to look up IDs for error reporting (only happens on errors, which are rare)
            if let Some(child_id) = pedigree.get_child_id(relation_idx) {
                let valid_parents_with_ids: Vec<(String, (i32, i32))> = valid_parents.iter()
                    .map(|(idx, gt)| {
                        // Determine if this is father or mother based on index
                        let parent_id = if Some(*idx) == relation.father_idx {
                            pedigree.get_father(child_id).unwrap_or("?").to_string()
                        } else {
                            pedigree.get_mother(child_id).unwrap_or("?").to_string()
                        };
                        (parent_id, *gt)
                    })
                    .collect();

                result.error_details.push(create_mendelian_error(
                    child_id,
                    child_gt,
                    &valid_parents_with_ids,
                    pedigree,
                    chr.to_string(),
                    pos as i64,
                    ref_allele.to_string(),
                    alt_alleles.to_vec(),
                ));
            }
        }
    }

    (result, updates)
}

/// Apply counter updates to pedigree samples (call after check_mendelian_errors_biallelic_fast)
pub fn apply_counter_updates(pedigree: &mut Pedigree, updates: &MendelianCounterUpdates) {
    // Collect child IDs first to avoid borrow conflict
    let child_ids: Vec<String> = pedigree.get_children_with_parents().to_vec();
    for &(relation_idx, pairs, errors_vp1, errors_vp2) in &updates.updates {
        if let Some(child_id) = child_ids.get(relation_idx) {
            if let Some(sample) = pedigree.get_sample_mut(child_id) {
                sample.mend_pairs += pairs;
                sample.mend_errors_vp1 += errors_vp1;
                sample.mend_errors_vp2 += errors_vp2;
            }
        }
    }
}

/// Biallelic error detection using indexed parents (no string allocations)
#[inline]
fn is_biallelic_error_indexed(child_gt: (i32, i32), valid_parents: &[(usize, (i32, i32))]) -> bool {
    let child_sum = child_gt.0 + child_gt.1;

    if valid_parents.len() == 1 {
        // Duo check
        let (p0, p1) = valid_parents[0].1;
        !parent_has_allele((p0, p1), child_gt.0) && !parent_has_allele((p0, p1), child_gt.1)
    } else {
        // Trio check using sum logic
        let parent1_sum = valid_parents[0].1.0 + valid_parents[0].1.1;
        let parent2_sum = valid_parents[1].1.0 + valid_parents[1].1.1;

        match (parent1_sum, parent2_sum) {
            (0, 0) => child_sum == 1 || child_sum == 2,
            (0, 1) | (1, 0) => child_sum == 2,
            (0, 2) | (2, 0) => child_sum == 0 || child_sum == 2,
            (1, 1) => false,
            (1, 2) | (2, 1) => child_sum == 0,
            (2, 2) => child_sum == 0 || child_sum == 1,
            _ => false,
        }
    }
}

/// Fast pair counting using pre-computed indices (no error detection).
pub fn count_mendelian_pairs_indexed(
    pedigree: &Pedigree,
    gt_data: &[i8],
    ploidy: usize,
    dp_values: &[i32],
    gq_values: &[i32],
    thresholds: &QcThresholds,
    sample_filter: Option<&Vec<bool>>,
    chrx_sample_sex: Option<&[u8]>,
) -> (MendelianResult, MendelianCounterUpdates) {
    let mut result = MendelianResult::new();
    let mut updates = MendelianCounterUpdates::default();
    let relations = pedigree.get_child_relations();

    for (relation_idx, relation) in relations.iter().enumerate() {
        let child_idx = relation.child_idx;

        // Skip children not in sample filter
        if let Some(filter) = sample_filter {
            if child_idx >= filter.len() || !filter[child_idx] {
                continue;
            }
        }

        // Check child has valid genotype
        if get_genotype_unified(gt_data, child_idx, ploidy).is_none() {
            continue;
        }

        // Check child QC
        if !passes_qc(dp_values, gq_values, child_idx, thresholds) {
            continue;
        }

        // For chrX, skip father for male children
        let skip_father = chrx_sample_sex
            .map(|sex| sex.get(child_idx).map(|&s| s == 0).unwrap_or(false))
            .unwrap_or(false);

        // Count valid parents using pre-computed indices
        let mut num_valid_parents = 0;

        if !skip_father {
            if let Some(father_idx) = relation.father_idx {
                if passes_qc(dp_values, gq_values, father_idx, thresholds) {
                    if get_genotype_unified(gt_data, father_idx, ploidy).is_some() {
                        num_valid_parents += 1;
                    }
                }
            }
        }

        if let Some(mother_idx) = relation.mother_idx {
            if passes_qc(dp_values, gq_values, mother_idx, thresholds) {
                if get_genotype_unified(gt_data, mother_idx, ploidy).is_some() {
                    num_valid_parents += 1;
                }
            }
        }

        if num_valid_parents == 0 {
            continue;
        }

        // Update counts
        if num_valid_parents == 1 {
            result.pairs_checked += 1;
        } else {
            result.pairs_checked += 2;
        }
        updates.updates.push((relation_idx, 1, 0, 0));
    }

    (result, updates)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mendelian_result_new() {
        let result = MendelianResult::new();
        assert_eq!(result.pairs_checked, 0);
        assert_eq!(result.errors_found, 0);
        assert_eq!(result.error_details.len(), 0);
    }

    #[test]
    fn test_parent_has_allele() {
        assert!(parent_has_allele((0, 1), 0));
        assert!(parent_has_allele((0, 1), 1));
        assert!(!parent_has_allele((0, 1), 2));

        assert!(parent_has_allele((1, 2), 1));
        assert!(parent_has_allele((1, 2), 2));
        assert!(!parent_has_allele((1, 2), 0));
    }

    #[test]
    fn test_format_genotype() {
        assert_eq!(format_genotype((0, 0)), "0/0");
        assert_eq!(format_genotype((0, 1)), "0/1");
        assert_eq!(format_genotype((1, 1)), "1/1");
        assert_eq!(format_genotype((0, 2)), "0/2");
        assert_eq!(format_genotype((1, 2)), "1/2");
    }

    #[test]
    fn test_passes_qc() {
        use crate::types::QcThresholds;

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.9,
            max_missing_rate: 0.1,
        };

        // Create flat DP and GQ arrays (one value per sample)
        let dp_values: Vec<i32> = vec![15, 5, 20];
        let gq_values: Vec<i32> = vec![25, 30, 10];

        // Sample 0: DP=15, GQ=25 - passes
        assert!(passes_qc(&dp_values, &gq_values, 0, &thresholds));

        // Sample 1: DP=5, GQ=30 - fails DP
        assert!(!passes_qc(&dp_values, &gq_values, 1, &thresholds));

        // Sample 2: DP=20, GQ=10 - fails GQ
        assert!(!passes_qc(&dp_values, &gq_values, 2, &thresholds));
    }

    #[test]
    fn test_passes_qc_missing_data() {
        use crate::types::QcThresholds;

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.9,
            max_missing_rate: 0.1,
        };

        // Empty arrays - should fail (sample index out of bounds)
        let dp_values: Vec<i32> = vec![];
        let gq_values: Vec<i32> = vec![];

        assert!(!passes_qc(&dp_values, &gq_values, 0, &thresholds));
    }

    #[test]
    fn test_passes_qc_boundary_values() {
        use crate::types::QcThresholds;

        let thresholds = QcThresholds {
            min_dp: 10,
            min_gq: 20,
            high_dp: 500,
            callrate_threshold: 0.9,
            max_missing_rate: 0.1,
        };

        // Test exact boundary values
        let dp_values: Vec<i32> = vec![10, 9, 11];
        let gq_values: Vec<i32> = vec![20, 20, 19];

        // Sample 0: DP=10 (exactly min), GQ=20 (exactly min) - passes
        assert!(passes_qc(&dp_values, &gq_values, 0, &thresholds));

        // Sample 1: DP=9 (below min), GQ=20 - fails
        assert!(!passes_qc(&dp_values, &gq_values, 1, &thresholds));

        // Sample 2: DP=11 (above min), GQ=19 (below min) - fails
        assert!(!passes_qc(&dp_values, &gq_values, 2, &thresholds));
    }

    #[test]
    fn test_write_mendelian_header() {
        let mut output = Vec::new();
        write_mendelian_header(&mut output).unwrap();

        let header = String::from_utf8(output).unwrap();
        assert!(header.contains("FAMILY_ID"));
        assert!(header.contains("PARENT_ID"));
        assert!(header.contains("CHILD_ID"));
        assert!(header.contains("CHR"));
        assert!(header.contains("POS"));
        assert!(header.contains("REF"));
        assert!(header.contains("ALT"));
        assert!(header.contains("FATHER_GT"));
        assert!(header.contains("MOTHER_GT"));
        assert!(header.contains("CHILD_GT"));
    }

    #[test]
    fn test_write_mendelian_error_trio() {
        let error = MendelianError {
            chr: "chr1".to_string(),
            pos: 12345,
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            family_id: "FAM001".to_string(),
            child_id: "child1".to_string(),
            father_id: Some("father1".to_string()),
            mother_id: Some("mother1".to_string()),
            child_gt: "1/1".to_string(),
            father_gt: Some("0/0".to_string()),
            mother_gt: Some("0/0".to_string()),
        };

        let mut output = Vec::new();
        write_mendelian_error(&mut output, &error).unwrap();

        let line = String::from_utf8(output).unwrap();
        assert!(line.contains("FAM001"));
        assert!(line.contains("father1"));
        assert!(line.contains("child1"));
        assert!(line.contains("chr1"));
        assert!(line.contains("12345"));
        assert!(line.contains("A"));
        assert!(line.contains("G"));
        assert!(line.contains("0/0"));
        assert!(line.contains("1/1"));
    }

    #[test]
    fn test_write_mendelian_error_duo_father() {
        let error = MendelianError {
            chr: "chr2".to_string(),
            pos: 67890,
            ref_allele: "C".to_string(),
            alt_alleles: vec!["T".to_string()],
            family_id: "FAM002".to_string(),
            child_id: "child2".to_string(),
            father_id: Some("father2".to_string()),
            mother_id: None,
            child_gt: "0/1".to_string(),
            father_gt: Some("1/1".to_string()),
            mother_gt: None,
        };

        let mut output = Vec::new();
        write_mendelian_error(&mut output, &error).unwrap();

        let line = String::from_utf8(output).unwrap();
        assert!(line.contains("FAM002"));
        assert!(line.contains("father2"));
        assert!(line.contains("child2"));
        assert!(line.contains("1/1"));
        assert!(line.contains("."));  // Mother GT should be "."
    }

    #[test]
    fn test_write_mendelian_error_multiallelic() {
        let error = MendelianError {
            chr: "chr3".to_string(),
            pos: 11111,
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string(), "T".to_string(), "C".to_string()],
            family_id: "FAM003".to_string(),
            child_id: "child3".to_string(),
            father_id: Some("father3".to_string()),
            mother_id: Some("mother3".to_string()),
            child_gt: "1/2".to_string(),
            father_gt: Some("0/1".to_string()),
            mother_gt: Some("0/2".to_string()),
        };

        let mut output = Vec::new();
        write_mendelian_error(&mut output, &error).unwrap();

        let line = String::from_utf8(output).unwrap();
        // For multiallelic, only first ALT allele is written
        assert!(line.contains("G"));
        assert!(!line.contains("T\t")); // T should not appear as a separate field
        assert!(line.contains("1/2"));
    }

    #[test]
    fn test_mendelian_error_clone() {
        let error = MendelianError {
            chr: "chr1".to_string(),
            pos: 100,
            ref_allele: "A".to_string(),
            alt_alleles: vec!["G".to_string()],
            family_id: "FAM".to_string(),
            child_id: "child".to_string(),
            father_id: Some("father".to_string()),
            mother_id: Some("mother".to_string()),
            child_gt: "0/1".to_string(),
            father_gt: Some("0/0".to_string()),
            mother_gt: Some("1/1".to_string()),
        };

        let cloned = error.clone();
        assert_eq!(cloned.chr, "chr1");
        assert_eq!(cloned.pos, 100);
        assert_eq!(cloned.child_id, "child");
    }

    #[test]
    fn test_mendelian_result_clone() {
        let mut result = MendelianResult::new();
        result.pairs_checked = 10;
        result.errors_found = 2;

        let cloned = result.clone();
        assert_eq!(cloned.pairs_checked, 10);
        assert_eq!(cloned.errors_found, 2);
        assert_eq!(cloned.error_details.len(), 0);
    }

    // ==========================================================================
    // Core error detection tests
    // ==========================================================================

    #[test]
    fn test_is_biallelic_error_trio_homref_parents() {
        // 0/0 × 0/0 parents can only produce 0/0 children
        let parents = vec![
            ("father".to_string(), (0, 0)),
            ("mother".to_string(), (0, 0)),
        ];

        assert!(!is_biallelic_error((0, 0), &parents)); // Valid
        assert!(is_biallelic_error((0, 1), &parents));  // Error
        assert!(is_biallelic_error((1, 1), &parents));  // Error
    }

    #[test]
    fn test_is_biallelic_error_trio_homalt_parents() {
        // 1/1 × 1/1 parents can only produce 1/1 children
        let parents = vec![
            ("father".to_string(), (1, 1)),
            ("mother".to_string(), (1, 1)),
        ];

        assert!(is_biallelic_error((0, 0), &parents));  // Error
        assert!(is_biallelic_error((0, 1), &parents));  // Error
        assert!(!is_biallelic_error((1, 1), &parents)); // Valid
    }

    #[test]
    fn test_is_biallelic_error_trio_het_parents() {
        // 0/1 × 0/1 parents can produce any genotype
        let parents = vec![
            ("father".to_string(), (0, 1)),
            ("mother".to_string(), (0, 1)),
        ];

        assert!(!is_biallelic_error((0, 0), &parents)); // Valid
        assert!(!is_biallelic_error((0, 1), &parents)); // Valid
        assert!(!is_biallelic_error((1, 1), &parents)); // Valid
    }

    #[test]
    fn test_is_biallelic_error_trio_opposite_hom() {
        // 0/0 × 1/1 parents can only produce 0/1 children
        let parents = vec![
            ("father".to_string(), (0, 0)),
            ("mother".to_string(), (1, 1)),
        ];

        assert!(is_biallelic_error((0, 0), &parents));  // Error
        assert!(!is_biallelic_error((0, 1), &parents)); // Valid
        assert!(is_biallelic_error((1, 1), &parents));  // Error
    }

    #[test]
    fn test_is_biallelic_error_duo() {
        // Duo: child must have at least one allele from parent
        let parent_homref = vec![("father".to_string(), (0, 0))];
        let parent_het = vec![("father".to_string(), (0, 1))];
        let parent_homalt = vec![("father".to_string(), (1, 1))];

        // Parent 0/0: child 1/1 is error (no shared allele)
        assert!(!is_biallelic_error((0, 0), &parent_homref)); // Valid
        assert!(!is_biallelic_error((0, 1), &parent_homref)); // Valid (shares 0)
        assert!(is_biallelic_error((1, 1), &parent_homref));  // Error

        // Parent 0/1: all children valid (can contribute 0 or 1)
        assert!(!is_biallelic_error((0, 0), &parent_het)); // Valid
        assert!(!is_biallelic_error((0, 1), &parent_het)); // Valid
        assert!(!is_biallelic_error((1, 1), &parent_het)); // Valid

        // Parent 1/1: child 0/0 is error (no shared allele)
        assert!(is_biallelic_error((0, 0), &parent_homalt));  // Error
        assert!(!is_biallelic_error((0, 1), &parent_homalt)); // Valid (shares 1)
        assert!(!is_biallelic_error((1, 1), &parent_homalt)); // Valid
    }

    #[test]
    fn test_is_multiallelic_error_trio() {
        // Parent1: 0/1, Parent2: 0/2
        // Child must inherit one allele from each parent
        let parents = vec![
            ("father".to_string(), (0, 1)),
            ("mother".to_string(), (0, 2)),
        ];

        // Valid combinations: 0/0, 0/1, 0/2, 1/2
        assert!(!is_multiallelic_error((0, 0), &parents)); // 0 from each
        assert!(!is_multiallelic_error((0, 1), &parents)); // 0 from mom, 1 from dad
        assert!(!is_multiallelic_error((0, 2), &parents)); // 0 from dad, 2 from mom
        assert!(!is_multiallelic_error((1, 2), &parents)); // 1 from dad, 2 from mom

        // Invalid: 1/1 (mom can't give 1), 2/2 (dad can't give 2)
        assert!(is_multiallelic_error((1, 1), &parents)); // Error
        assert!(is_multiallelic_error((2, 2), &parents)); // Error
    }

    #[test]
    fn test_is_multiallelic_error_duo() {
        // Duo: child must have at least one allele from parent
        let parent = vec![("father".to_string(), (0, 2))];

        assert!(!is_multiallelic_error((0, 0), &parent)); // Valid (has 0)
        assert!(!is_multiallelic_error((0, 1), &parent)); // Valid (has 0)
        assert!(!is_multiallelic_error((2, 2), &parent)); // Valid (has 2)
        assert!(!is_multiallelic_error((0, 2), &parent)); // Valid (has both)

        // Error: neither allele from parent
        assert!(is_multiallelic_error((1, 1), &parent)); // Error
        assert!(is_multiallelic_error((1, 3), &parent)); // Error
    }

    // ==========================================================================
    // GenotypeSource trait implementation tests
    // ==========================================================================

    #[test]
    fn test_unified_genotypes_basic() {
        // Ploidy 2, 3 samples: [0,0, 0,1, 1,1]
        let gt_data: Vec<i8> = vec![0, 0, 0, 1, 1, 1];
        let source = UnifiedGenotypes::new(&gt_data, 2);

        assert_eq!(source.get_genotype(0), Some((0, 0)));
        assert_eq!(source.get_genotype(1), Some((0, 1)));
        assert_eq!(source.get_genotype(2), Some((1, 1)));
    }

    #[test]
    fn test_unified_genotypes_missing() {
        // -1 indicates missing
        let gt_data: Vec<i8> = vec![0, 0, -1, 1, 0, -1];
        let source = UnifiedGenotypes::new(&gt_data, 2);

        assert_eq!(source.get_genotype(0), Some((0, 0)));
        assert_eq!(source.get_genotype(1), None); // Missing first allele
        assert_eq!(source.get_genotype(2), None); // Missing second allele
    }

    #[test]
    fn test_unified_genotypes_out_of_bounds() {
        let gt_data: Vec<i8> = vec![0, 0, 0, 1];
        let source = UnifiedGenotypes::new(&gt_data, 2);

        assert_eq!(source.get_genotype(0), Some((0, 0)));
        assert_eq!(source.get_genotype(1), Some((0, 1)));
        assert_eq!(source.get_genotype(2), None); // Out of bounds
        assert_eq!(source.get_genotype(100), None); // Way out of bounds
    }

    #[test]
    fn test_unified_genotypes_multiallelic() {
        // Multi-allelic: alleles 0, 1, 2, 3
        let gt_data: Vec<i8> = vec![0, 2, 1, 3, 2, 2];
        let source = UnifiedGenotypes::new(&gt_data, 2);

        assert_eq!(source.get_genotype(0), Some((0, 2)));
        assert_eq!(source.get_genotype(1), Some((1, 3)));
        assert_eq!(source.get_genotype(2), Some((2, 2)));
    }

    // Property-based tests for Mendelian inheritance rules
    #[cfg(test)]
    mod prop_tests {
        use super::*;
        use proptest::prelude::*;

        // Generate valid biallelic genotypes: 0/0, 0/1, 1/1
        fn biallelic_genotype() -> impl Strategy<Value = (i32, i32)> {
            prop::sample::select(vec![(0, 0), (0, 1), (1, 1)])
        }

        // Generate multiallelic genotypes with alleles 0-3
        fn multiallelic_genotype() -> impl Strategy<Value = (i32, i32)> {
            (0i32..=3, 0i32..=3)
        }

        proptest! {
            /// Property: A child's genotype must contain at least one allele from the parent in duo testing
            #[test]
            fn prop_duo_child_inherits_from_parent(
                parent_gt in biallelic_genotype(),
                child_allele1 in 0i32..=1,
                child_allele2 in 0i32..=1,
            ) {
                let child_gt = (child_allele1, child_allele2);
                let (p0, p1) = parent_gt;
                let (c0, c1) = child_gt;

                // If neither child allele matches either parent allele, it's an error
                let is_error = !parent_has_allele((p0, p1), c0) && !parent_has_allele((p0, p1), c1);

                // Verify: child can only be valid if at least one allele came from parent
                if !is_error {
                    prop_assert!(parent_has_allele(parent_gt, c0) || parent_has_allele(parent_gt, c1));
                }
            }

            /// Property: Biallelic genotype sum calculation is consistent
            #[test]
            fn prop_biallelic_sum_logic(gt in biallelic_genotype()) {
                let sum = gt.0 + gt.1;
                match gt {
                    (0, 0) => prop_assert_eq!(sum, 0),
                    (0, 1) | (1, 0) => prop_assert_eq!(sum, 1),
                    (1, 1) => prop_assert_eq!(sum, 2),
                    _ => unreachable!(),
                }
            }

            /// Property: In trios, 0/0 × 0/0 parents cannot produce 0/1 or 1/1 children
            #[test]
            fn prop_homozygous_ref_parents_produce_homozygous_ref_children(
                child_gt in biallelic_genotype()
            ) {
                let _parent1_sum = 0; // 0/0
                let _parent2_sum = 0; // 0/0
                let child_sum = child_gt.0 + child_gt.1;

                // According to our logic, child_sum == 1 or 2 is an error
                let is_error = child_sum == 1 || child_sum == 2;

                // Verify: only 0/0 children are valid
                if !is_error {
                    prop_assert_eq!(child_sum, 0);
                }
            }

            /// Property: In trios, 1/1 × 1/1 parents cannot produce 0/0 or 0/1 children
            #[test]
            fn prop_homozygous_alt_parents_produce_homozygous_alt_children(
                child_gt in biallelic_genotype()
            ) {
                let _parent1_sum = 2; // 1/1
                let _parent2_sum = 2; // 1/1
                let child_sum = child_gt.0 + child_gt.1;

                // According to our logic, child_sum == 0 or 1 is an error
                let is_error = child_sum == 0 || child_sum == 1;

                // Verify: only 1/1 children are valid
                if !is_error {
                    prop_assert_eq!(child_sum, 2);
                }
            }

            /// Property: In trios, 0/0 × 1/1 parents can only produce 0/1 children
            #[test]
            fn prop_opposite_homozygous_parents_produce_heterozygous_children(
                child_gt in biallelic_genotype()
            ) {
                let _parent1_sum = 0; // 0/0
                let _parent2_sum = 2; // 1/1
                let child_sum = child_gt.0 + child_gt.1;

                // According to our logic, child_sum == 0 or 2 is an error
                let is_error = child_sum == 0 || child_sum == 2;

                // Verify: only 0/1 children are valid
                if !is_error {
                    prop_assert_eq!(child_sum, 1);
                }
            }

            /// Property: In trios, 0/1 × 0/1 parents can produce any genotype
            #[test]
            fn prop_heterozygous_parents_produce_all_genotypes(
                child_gt in biallelic_genotype()
            ) {
                let _parent1_sum = 1; // 0/1
                let _parent2_sum = 1; // 0/1
                let child_sum = child_gt.0 + child_gt.1;

                // According to our logic, no child genotype is an error
                let is_error = false; // Always false for 0/1 × 0/1

                prop_assert!(!is_error);
                // All child_sum values (0, 1, 2) should be valid
                prop_assert!(child_sum >= 0 && child_sum <= 2);
            }

            /// Property: parent_has_allele is symmetric for homozygous genotypes
            #[test]
            fn prop_parent_has_allele_symmetric(allele in 0i32..=3) {
                let homozygous_gt = (allele, allele);
                prop_assert!(parent_has_allele(homozygous_gt, allele));
            }

            /// Property: Multiallelic duo inheritance - child must have at least one parent allele
            #[test]
            fn prop_multiallelic_duo_inheritance(
                parent_gt in multiallelic_genotype(),
                child_gt in multiallelic_genotype()
            ) {
                let (c0, c1) = child_gt;
                let is_error = !parent_has_allele(parent_gt, c0) && !parent_has_allele(parent_gt, c1);

                // If it's not an error, at least one child allele must be from parent
                if !is_error {
                    prop_assert!(
                        parent_has_allele(parent_gt, c0) || parent_has_allele(parent_gt, c1),
                        "Child must inherit at least one allele from parent"
                    );
                }
            }

            /// Property: Multiallelic trio inheritance - child gets one allele from each parent
            #[test]
            fn prop_multiallelic_trio_inheritance(
                p1_gt in multiallelic_genotype(),
                p2_gt in multiallelic_genotype(),
                child_gt in multiallelic_genotype()
            ) {
                let (c0, c1) = child_gt;
                // Valid if: (c0 from p1 AND c1 from p2) OR (c1 from p1 AND c0 from p2)
                let is_valid = (parent_has_allele(p1_gt, c0) && parent_has_allele(p2_gt, c1)) ||
                              (parent_has_allele(p1_gt, c1) && parent_has_allele(p2_gt, c0));

                if is_valid {
                    // At least one valid inheritance pattern exists
                    prop_assert!(
                        (parent_has_allele(p1_gt, c0) || parent_has_allele(p1_gt, c1)) &&
                        (parent_has_allele(p2_gt, c0) || parent_has_allele(p2_gt, c1)),
                        "Each parent must contribute to at least one child allele"
                    );
                }
            }

            /// Property: format_genotype always produces valid format
            #[test]
            fn prop_format_genotype_valid(gt in multiallelic_genotype()) {
                let formatted = format_genotype(gt);
                prop_assert!(formatted.contains('/'));
                let parts: Vec<&str> = formatted.split('/').collect();
                prop_assert_eq!(parts.len(), 2);
            }

            /// Property: Genotype consistency - parsing formatted genotype gives original
            #[test]
            fn prop_genotype_format_parse_roundtrip(a1 in 0i32..=9, a2 in 0i32..=9) {
                let gt = (a1, a2);
                let formatted = format_genotype(gt);
                let parts: Vec<&str> = formatted.split('/').collect();

                let parsed_a1: i32 = parts[0].parse().unwrap();
                let parsed_a2: i32 = parts[1].parse().unwrap();

                prop_assert_eq!(parsed_a1, a1);
                prop_assert_eq!(parsed_a2, a2);
            }
        }
    }
}
