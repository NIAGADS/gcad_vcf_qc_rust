//! TSV output operations for QC analysis.
//!
//! This module handles all TSV file output operations:
//! - `write_tsv_output`: Generate variant-level QC summary TSV file
//! - `write_sample_summary`: Generate per-sample statistics TSV file

use anyhow::Result;
use std::path::PathBuf;
use std::fs::File;
use std::io::{BufWriter, Write as IoWrite};
use crate::types::{QcThresholds, VariantRecord, SampleStats};
use crate::qc::calculate_recommended_drop;

/// Format a float with the specified precision, removing trailing zeros
/// Examples: 100.00 -> 100, 2.500 -> 2.5, 0.660 -> 0.66, 2.625 -> 2.625
fn fmt_float(value: f64, precision: usize) -> String {
    let formatted = format!("{:.prec$}", value, prec = precision);

    // Only trim if there's a decimal point
    if formatted.contains('.') {
        formatted
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string()
    } else {
        formatted
    }
}

/// Format a float with precision, removing trailing zeros (for f32)
fn fmt_float32(value: f32, precision: usize) -> String {
    fmt_float(value as f64, precision)
}

/// Create a new TSV writer with header
pub fn create_tsv_writer(output_path: &PathBuf) -> Result<BufWriter<File>> {
    let file = File::create(output_path)?;
    // Use 1MB buffer for improved write performance
    let mut writer = BufWriter::with_capacity(1_048_576, file);

    // Write header
    writeln!(
        writer,
        "CHR\tPOS\tPassRR\tPassRA\tPassAA\tFailRR\tFailRA\tFailAA\tMissing\tGT_Failed\tMaleHet\trsID\tRefAllele\tAltAllele\tVTYPE\tMultiAllele\tQUAL\tGLNexusPass\tMono\tCallRate\tCallBad\tAltAF\tMeanDepth\tHiDepth\tABHet\tRecommendedDrop\tMend_Incon\tMend_pairs\tpropMI"
    )?;

    Ok(writer)
}

/// Format a slice of counts as comma-separated, collapsing if all values are identical
/// Example: [0,0,0,0] becomes "0", [1,2,3] becomes "1,2,3"
fn format_counts_collapsed(counts: &[u32]) -> String {
    if counts.is_empty() {
        return "0".to_string();
    }
    let first = counts[0];
    if counts.iter().all(|&x| x == first) {
        first.to_string()
    } else {
        counts.iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",")
    }
}

/// Format chrX counts as "male_counts;female_counts" where each side is comma-separated
/// Example: "9,20,0,0;550,22,0,1" means male counts [9,20,0,0] and female counts [550,22,0,1]
/// Each side is independently collapsed if all values are identical
/// Example: "0,0,0,0;550,22,0,1" becomes "0;550,22,0,1"
fn format_chrx_counts(male: &[u32], female: &[u32]) -> String {
    format!("{};{}", format_counts_collapsed(male), format_counts_collapsed(female))
}

/// Write a batch of variant records to an existing TSV writer
/// male_sample_count: For chrX variants, the number of male samples (for binomial test)
pub fn write_tsv_batch(
    writer: &mut BufWriter<File>,
    records: &[VariantRecord],
    thresholds: &QcThresholds,
    male_sample_count: Option<usize>,
) -> Result<()> {

    for record in records {
        let call_rate = record.stats.call_rate();
        let call_bad = if call_rate < (1.0 - thresholds.max_missing_rate) { 1 } else { 0 };
        let alt_af_vec = record.stats.alt_af();
        let alt_af_str = alt_af_vec.iter()
            .map(|x| fmt_float(*x, 6))
            .collect::<Vec<_>>()
            .join(",");
        let mean_depth = record.stats.mean_depth();
        let hi_depth = if mean_depth > thresholds.high_dp as f64 { 1 } else { 0 };
        let recommended_drop = calculate_recommended_drop(record, thresholds, male_sample_count);

        // Check if this is a chrX variant (has male/female tracking vectors)
        let is_chrx = record.stats.is_chrx_mode();

        // Format per-allele counts - use male;female format for chrX, regular format otherwise
        let (pass_rr_str, pass_ra_str, pass_aa_str, fail_rr_str, fail_ra_str, fail_aa_str) = if is_chrx {
            // For chrX, PassRA/FailRA need to append compound het pair counts
            // Males can't have compound hets on chrX, so male compound counts are always 0
            let pass_ra = {
                let num_compound = record.stats.pass_compound_het_female.len();
                if num_compound > 0 {
                    // Append zeros to male counts, actual counts to female counts
                    let mut male_counts: Vec<u32> = record.stats.pass_ra_male.clone();
                    let mut female_counts: Vec<u32> = record.stats.pass_ra_female.clone();
                    male_counts.extend(std::iter::repeat(0).take(num_compound));
                    female_counts.extend(record.stats.pass_compound_het_female.iter().copied());
                    format_chrx_counts(&male_counts, &female_counts)
                } else {
                    format_chrx_counts(&record.stats.pass_ra_male, &record.stats.pass_ra_female)
                }
            };
            let fail_ra = {
                let num_compound = record.stats.fail_compound_het_female.len();
                if num_compound > 0 {
                    let mut male_counts: Vec<u32> = record.stats.fail_ra_male.clone();
                    let mut female_counts: Vec<u32> = record.stats.fail_ra_female.clone();
                    male_counts.extend(std::iter::repeat(0).take(num_compound));
                    female_counts.extend(record.stats.fail_compound_het_female.iter().copied());
                    format_chrx_counts(&male_counts, &female_counts)
                } else {
                    format_chrx_counts(&record.stats.fail_ra_male, &record.stats.fail_ra_female)
                }
            };
            (
                format_chrx_counts(&record.stats.pass_rr_male, &record.stats.pass_rr_female),
                pass_ra,
                format_chrx_counts(&record.stats.pass_aa_male, &record.stats.pass_aa_female),
                format_chrx_counts(&record.stats.fail_rr_male, &record.stats.fail_rr_female),
                fail_ra,
                format_chrx_counts(&record.stats.fail_aa_male, &record.stats.fail_aa_female),
            )
        } else {
            // Regular format - collapse if all values identical
            let pass_rr = format_counts_collapsed(&record.stats.pass_rr);
            // PassRA: per-allele het counts (0/1, 0/2, etc.) + compound het pair counts at the end
            // Collapse if all values are identical (e.g., "0,0,0,0" -> "0")
            let pass_ra = {
                let mut all_counts: Vec<u32> = record.stats.pass_ra.clone();
                all_counts.extend(record.stats.pass_compound_het.iter().copied());
                format_counts_collapsed(&all_counts)
            };
            let pass_aa = format_counts_collapsed(&record.stats.pass_aa);
            let fail_rr = format_counts_collapsed(&record.stats.fail_rr);
            // FailRA: per-allele het counts + compound het pair counts at the end
            let fail_ra = {
                let mut all_counts: Vec<u32> = record.stats.fail_ra.clone();
                all_counts.extend(record.stats.fail_compound_het.iter().copied());
                format_counts_collapsed(&all_counts)
            };
            let fail_aa = format_counts_collapsed(&record.stats.fail_aa);
            (pass_rr, pass_ra, pass_aa, fail_rr, fail_ra, fail_aa)
        };

        // MaleHet column - only non-zero for chrX variants with male het errors
        let male_het = record.stats.male_het_count;

        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            record.chr,
            record.pos,
            pass_rr_str,
            pass_ra_str,
            pass_aa_str,
            fail_rr_str,
            fail_ra_str,
            fail_aa_str,
            record.stats.missing,
            record.stats.gt_failed,
            male_het,
            record.rs_id,
            record.ref_allele,
            record.alt_alleles.join(","),
            record.vtype,
            record.multiallele,
            fmt_float32(record.qual, 2),
            record.glnexus_pass,
            record.mono,
            fmt_float(call_rate, 6),
            call_bad,
            alt_af_str,
            fmt_float(mean_depth, 1),
            hi_depth,
            record.abhet,
            recommended_drop,
            record.stats.mend_incon,
            record.stats.mend_pairs,
            fmt_float(record.stats.prop_mi, 6)
        )?;
    }

    Ok(())
}

/// Legacy function: write all records at once (kept for compatibility/testing)
#[allow(dead_code)]
pub fn write_tsv_output(
    records: &[VariantRecord],
    output_path: &PathBuf,
    thresholds: &QcThresholds,
    male_sample_count: Option<usize>,
) -> Result<()> {
    let mut writer = create_tsv_writer(output_path)?;
    write_tsv_batch(&mut writer, records, thresholds, male_sample_count)?;
    writer.flush()?;
    Ok(())
}

pub fn write_sample_summary(
    sample_stats: &[SampleStats],
    output_path: &PathBuf,
    pedigree: Option<&crate::pedigree::Pedigree>,
) -> Result<()> {
    // Look up sex from pedigree; unknown samples match their diploid processing
    write_sample_summary_with_sex(sample_stats, output_path, &|sample_id| {
        pedigree
            .and_then(|p| p.get_sample(sample_id))
            .map(|s| s.sex)
            .unwrap_or(crate::pedigree::DEFAULT_SEX)
    })
}

/// Like [`write_sample_summary`], with the Sex column supplied by `sex_of(SampleID)`
/// (used by `merge`, whose sex values come from the parsed parts rather than a pedigree).
pub fn write_sample_summary_with_sex(
    sample_stats: &[SampleStats],
    output_path: &PathBuf,
    sex_of: &dyn Fn(&str) -> u8,
) -> Result<()> {
    let file = File::create(output_path)?;
    // Use 1MB buffer for improved write performance
    let mut writer = BufWriter::with_capacity(1_048_576, file);

    // Sort sample_stats by SampleID
    let mut sorted_samples: Vec<_> = sample_stats.iter().collect();
    sorted_samples.sort_by(|a, b| a.sample_id.cmp(&b.sample_id));

    // Write header with Sex as the 2nd column
    writeln!(
        writer,
        "SampleID\tSex\ttotal_nRR_Bi\ttotal_nRA_Bi\ttotal_nAA_Bi\tMissing_Bi\tSet_Missing_Bi\tIndDepthSum_Bi\tIndMeanDepth_Bi\ttotal_nRR_Multi\ttotal_nRA_Multi\ttotal_nAA_Multi\tMissing_Multi\tSet_Missing_Multi\tIndDepthSum_Multi\tIndMeanDepth_Multi\tSingleton_Bi\tPrivate_Doubleton_Bi\tDoubleton_Bi\tSingleton_Multi\tPrivate_Doubleton_Multi\tDoubleton_Multi\tHetHom_Bi\tHetHom_Multi\tTi_Bi\tTv_Bi\tTiTvRatio_Bi\tTi_Multi\tTv_Multi\tTiTvRatio_Multi\t1P_MI\t2P_MI\tMI_pairs\tNon_Missing_Indels_Bi\tNon_Missing_Indels_Multi"
    )?;

    for sample in sorted_samples {
        let sex = sex_of(&sample.sample_id);

        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample.sample_id,
            sex,
            sample.total_nrr_bi,
            sample.total_nra_bi,
            sample.total_naa_bi,
            sample.missing_bi,
            sample.set_missing_bi,
            sample.ind_depth_sum_bi,
            fmt_float(sample.ind_mean_depth_bi(), 1),
            sample.total_nrr_multi,
            sample.total_nra_multi,
            sample.total_naa_multi,
            sample.missing_multi,
            sample.set_missing_multi,
            sample.ind_depth_sum_multi,
            fmt_float(sample.ind_mean_depth_multi(), 1),
            sample.singleton_bi,
            sample.private_doubleton_bi,
            sample.doubleton_bi,
            sample.singleton_multi,
            sample.private_doubleton_multi,
            sample.doubleton_multi,
            fmt_float(sample.het_hom_bi(), 3),
            fmt_float(sample.het_hom_multi(), 3),
            sample.ti_bi,
            sample.tv_bi,
            fmt_float(sample.titv_ratio_bi(), 3),
            sample.ti_multi,
            sample.tv_multi,
            fmt_float(sample.titv_ratio_multi(), 3),
            sample.mend_errors_vp1,
            sample.mend_errors_vp2,
            sample.mend_pairs,
            sample.non_missing_indels_bi,
            sample.non_missing_indels_multi
        )?;
    }

    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pedigree::Pedigree;
    use tempfile::NamedTempFile;

    /// Read the Sex column of a sample summary into (SampleID, Sex) pairs
    fn read_sex_column(path: &std::path::Path) -> Vec<(String, String)> {
        std::fs::read_to_string(path).unwrap()
            .lines()
            .skip(1)
            .map(|line| {
                let mut fields = line.split('\t');
                (fields.next().unwrap().to_string(), fields.next().unwrap().to_string())
            })
            .collect()
    }

    #[test]
    fn test_sample_summary_sex_defaults_to_female_when_not_in_fam() -> Result<()> {
        // Samples absent from the FAM are processed as female (diploid) in chrX mode,
        // so the summary must report them the same way
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "male1\tfam1\tmale1\t0\t0\t0")?;
        writeln!(fam_file, "female1\tfam1\tfemale1\t0\t0\t1")?;
        fam_file.flush()?;

        let names: Vec<String> = ["male1", "female1", "unlisted1"].iter().map(|s| s.to_string()).collect();
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &names)?;
        let output = NamedTempFile::new()?;
        write_sample_summary(&SampleStats::from_names(&names), &output.path().to_path_buf(), Some(&pedigree))?;

        assert_eq!(read_sex_column(output.path()), vec![
            ("female1".to_string(), "1".to_string()),
            ("male1".to_string(), "0".to_string()),
            ("unlisted1".to_string(), "1".to_string()),
        ]);
        Ok(())
    }

    #[test]
    fn test_sample_summary_sex_defaults_to_female_without_fam() -> Result<()> {
        // Without a FAM every sample is processed as diploid
        let names = vec!["sample1".to_string()];
        let output = NamedTempFile::new()?;
        write_sample_summary(&SampleStats::from_names(&names), &output.path().to_path_buf(), None)?;

        assert_eq!(read_sex_column(output.path()), vec![("sample1".to_string(), "1".to_string())]);
        Ok(())
    }
}
