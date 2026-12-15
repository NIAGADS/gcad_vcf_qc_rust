//! Support for VCFs masked by `varoco-export --enable-qc`.
//!
//! Such files carry a `##varoco_exportQC=min_dp=<D>,min_gq=<G>` header line
//! recording the thresholds the export was masked with.
//!
//! [`prepare`] is the entry point used by the QC pipeline: it decides whether the input is a
//! masked export and, if so, builds the [`Restorer`] that puts the masked genotypes back.

use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::path::PathBuf;

use crate::types::QcThresholds;
use crate::variant_reader::VariantReader;

mod companion;
mod discovery;
mod header;
mod restore;
mod row_group_read;
mod sample_mapping;
mod stream;
#[cfg(test)]
mod test_support;

pub use companion::{open_companions, CompanionFile, CompanionSet};
pub use discovery::discover;
pub use header::{check_thresholds, detect, VarocoQc};
pub use restore::{Restorer, RestorerConfig};
pub use sample_mapping::{from_sample_map, infer as infer_sample_columns, SampleColumnMap};
pub use stream::{spawn as spawn_site_groups, SiteGroup};

/// Where the varoco companion inputs come from.
#[derive(Debug, Clone, Default)]
pub struct VarocoOptions {
    /// Path of the input VCF, used to discover the companions; `None` when there is no VCF file
    /// (SAV input).
    pub vcf_path: Option<PathBuf>,
    /// Explicit `--qc-parquet` files, in the order given. Empty means discover them.
    pub qc_parquet: Vec<PathBuf>,
    /// `--sample-map` file; wins over inferring the mapping from the companions.
    pub sample_map: Option<PathBuf>,
    /// Where the Restorer writes the unexplained-cells TSV.
    pub unexplained_path: PathBuf,
}

/// Sets up companion restoration for `reader`, or returns `None` when the input is not a
/// masked export.
///
/// `full_sample_names` are all samples of the VCF header (before any `--sample-list`
/// subsetting); `parsed_sample_names` are the samples the reader actually parses. `region` is
/// 1-based inclusive. Call after the reader's samples and region are set up.
pub fn prepare<R: VariantReader + ?Sized>(
    reader: &mut R,
    options: &VarocoOptions,
    thresholds: &QcThresholds,
    full_sample_names: &[String],
    parsed_sample_names: &[String],
    region: Option<(String, u64, u64)>,
) -> Result<Option<Restorer>> {
    let Some(varoco) = detect(&reader.header_lines())? else {
        if !options.qc_parquet.is_empty() || options.sample_map.is_some() {
            bail!(
                "--qc-parquet/--sample-map were given but the input VCF has no \
                 ##varoco_exportQC header, so it is not a varoco-masked export"
            );
        }
        return Ok(None);
    };
    check_thresholds(varoco, thresholds.min_dp, thresholds.min_gq)?;
    reader.enable_rnc()?;

    let paths = match (&options.vcf_path, options.qc_parquet.is_empty()) {
        (Some(vcf), _) => discover(vcf, &options.qc_parquet)?,
        (None, false) => options.qc_parquet.clone(),
        (None, true) => bail!(
            "masked varoco export detected but there is no VCF path to find the companion \
             qc.parquet files from; pass --qc-parquet"
        ),
    };
    let set = open_companions(&paths, varoco).context("failed to open qc.parquet companions")?;

    let (column_map, method) = match &options.sample_map {
        Some(map) => (
            from_sample_map(map, full_sample_names)
                .with_context(|| format!("failed to use --sample-map {}", map.display()))?,
            "--sample-map",
        ),
        None => (
            infer_sample_columns(&set, full_sample_names.len())
                .context("failed to infer the sample_idx to VCF column mapping from the companions")?,
            "inferred from the distinct sample_idx values",
        ),
    };

    log::info!(
        "Masked varoco export detected (min_dp={}, min_gq={}): restoring masked genotypes from {} companion file(s)",
        varoco.min_dp,
        varoco.min_gq,
        set.files.len()
    );
    log_companion_files(&set);
    log::info!(
        "Unexplained masked cells (if any) are written to {}",
        options.unexplained_path.display()
    );
    log_versions(&set);
    log::info!("Sample column mapping: {}", method);

    let parsed_index: HashMap<&str, u32> = parsed_sample_names
        .iter()
        .enumerate()
        .map(|(i, name)| (name.as_str(), i as u32))
        .collect();
    let parsed_index_of_column: Vec<u32> = full_sample_names
        .iter()
        .map(|name| parsed_index.get(name.as_str()).copied().unwrap_or(u32::MAX))
        .collect();

    let (site_region, expected_rows) = match &region {
        Some((_, start, end)) => (Some((*start as u32, *end as u32)), None),
        None => (None, Some(set.total_rows)),
    };
    let groups = spawn_site_groups(&set, site_region)?;
    let restorer = Restorer::new(
        Box::new(groups),
        RestorerConfig {
            varoco,
            chrom: set.chrom.clone(),
            column_map,
            parsed_index_of_column,
            parsed_sample_names: parsed_sample_names.to_vec(),
            expected_rows,
            last_companion_pos: set.files.iter().filter_map(|f| f.last_pos).max(),
            unexplained_path: options.unexplained_path.clone(),
        },
    )?;
    Ok(Some(restorer))
}

/// Stops a run that reads a varoco-masked export through the htslib reader.
///
/// The htslib path cannot restore the masked genotypes (it has no RNC and no companion
/// support), so it would silently compute QC on masked data. Call right after opening an
/// htslib reader; any `##varoco_exportQC` header line is an error.
pub fn reject_masked_htslib(header: &rust_htslib::bcf::header::HeaderView) -> Result<()> {
    use rust_htslib::bcf::header::HeaderRecord;

    let masked = header.header_records().into_iter().any(
        |record| matches!(record, HeaderRecord::Generic { key, .. } if key == "varoco_exportQC"),
    );
    if masked {
        bail!(
            "the input VCF is a varoco-masked export (##varoco_exportQC header), which can only \
             be processed with --flash on a local or mounted path (e.g. an s3fs/mountpoint \
             mount); the htslib reader, including s3:// URLs, cannot restore the masked genotypes"
        );
    }
    Ok(())
}

/// Stops a run that reads a varoco-masked export through the SAV reader.
///
/// The SAV reader has no RNC and no companion support, so it would silently compute QC on
/// masked data. `header_lines` are the `##key=value` lines of the SAV file's header; any
/// `##varoco_exportQC` line is an error.
pub fn reject_masked_sav(header_lines: &[Vec<u8>]) -> Result<()> {
    if detect(header_lines)?.is_some() {
        bail!(
            "the input SAV file was converted from a varoco-masked export (##varoco_exportQC \
             header); masked varoco exports are only supported with --flash on the original VCF \
             (the SAV reader cannot restore the masked genotypes)"
        );
    }
    Ok(())
}

/// Logs which companion files are used: directory, naming form and count, first and last file
/// names at INFO; the full list at Debug.
fn log_companion_files(set: &CompanionSet) {
    let (Some(first), Some(last)) = (set.files.first(), set.files.last()) else {
        return;
    };
    let name = |f: &CompanionFile| {
        f.path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| f.path.display().to_string())
    };
    let dir = first
        .path
        .parent()
        .map(|d| d.display().to_string())
        .unwrap_or_default();
    let dir = if dir.is_empty() { ".".to_string() } else { dir };
    let form = if name(first).contains(".shard_") {
        format!("{} sharded .shard_<i>.qc.parquet files", set.files.len())
    } else {
        format!("{} .qc.parquet file(s)", set.files.len())
    };
    if set.files.len() == 1 {
        log::info!("Companions: {form} in {dir}: {}", name(first));
    } else {
        log::info!(
            "Companions: {form} in {dir}, first {}, last {}",
            name(first),
            name(last)
        );
    }
    for file in &set.files {
        log::debug!("  companion: {}", file.path.display());
    }
}

/// Logs the `varoco.version` of the companions; warns when the shards disagree.
fn log_versions(set: &CompanionSet) {
    let mut versions: Vec<&str> = Vec::new();
    for version in set.files.iter().filter_map(|f| f.version.as_deref()) {
        if !versions.contains(&version) {
            versions.push(version);
        }
    }
    match versions.as_slice() {
        [] => log::info!("varoco version: not recorded in the companions"),
        [one] => log::info!("varoco version: {}", one),
        many => log::warn!(
            "companion shards come from different varoco versions: {}",
            many.join("; ")
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn masked_sav_header_is_rejected() {
        let lines = vec![
            b"##fileformat=VCFv4.2".to_vec(),
            b"##varoco_exportQC=min_dp=10,min_gq=20".to_vec(),
        ];
        let err = reject_masked_sav(&lines).unwrap_err().to_string();
        assert!(err.contains("--flash") && err.contains("varoco"), "{err}");
    }

    #[test]
    fn unmasked_sav_header_is_accepted() {
        assert!(reject_masked_sav(&[b"##fileformat=VCFv4.2".to_vec()]).is_ok());
        assert!(reject_masked_sav(&[]).is_ok());
    }
}
