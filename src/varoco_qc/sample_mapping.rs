//! Mapping from varoco store `sample_idx` values to VCF sample columns.
//!
//! Companion rows identify samples by `sample_idx`, the varoco store's id. varoco writes the
//! VCF columns in ascending `sample_idx` order of the exported samples, so the j-th smallest
//! exported id is column j.

use anyhow::{bail, Context, Result};
use arrow_array::{Array, StringArray, UInt32Array};
use parquet::arrow::arrow_reader::{ArrowReaderOptions, ParquetRecordBatchReaderBuilder};
use parquet::arrow::ProjectionMask;
use std::collections::HashMap;
use std::fs::File;
use std::path::Path;

use super::CompanionSet;

/// Marks a `sample_idx` that is not an exported sample.
const ABSENT: u32 = u32::MAX;

/// Maps a `sample_idx` to its 0-based VCF sample column.
#[derive(Debug, Clone)]
pub struct SampleColumnMap {
    /// Dense, indexed by `sample_idx`; `ABSENT` for ids that are not exported.
    columns: Vec<u32>,
}

impl SampleColumnMap {
    /// Builds a map from a dense `sample_idx` -> column table (`u32::MAX` = absent), for tests.
    #[cfg(test)]
    pub(crate) fn from_columns(columns: Vec<u32>) -> Self {
        Self { columns }
    }

    /// The 0-based VCF sample column of `sample_idx`, `None` if it is not an exported sample.
    pub fn column(&self, sample_idx: u32) -> Option<usize> {
        match self.columns.get(sample_idx as usize) {
            Some(&c) if c != ABSENT => Some(c as usize),
            _ => None,
        }
    }
}

/// Infers the mapping from the distinct `sample_idx` values in the companions: the j-th
/// smallest distinct id is column j.
///
/// Reads only the `sample_idx` column, file by file, and stops as soon as it has seen
/// `header_sample_count` distinct ids. Seeing more ids than that, or running out of rows
/// with fewer, is an error (a sample with no masked cells is invisible to this method).
pub fn infer(set: &CompanionSet, header_sample_count: usize) -> Result<SampleColumnMap> {
    // Bitset over sample_idx, grown on demand.
    let mut seen: Vec<u64> = Vec::new();
    let mut distinct = 0usize;

    'files: for file in &set.files {
        if distinct >= header_sample_count {
            break;
        }
        let reader_file = File::open(&file.path)
            .with_context(|| format!("failed to open {}", file.path.display()))?;
        let builder = ParquetRecordBatchReaderBuilder::try_new_with_options(
            reader_file,
            ArrowReaderOptions::new().with_skip_arrow_metadata(true),
        )
        .with_context(|| format!("failed to read {}", file.path.display()))?;
        let column = column_index(&builder, "sample_idx")
            .with_context(|| format!("{}", file.path.display()))?;
        let mask = ProjectionMask::leaves(builder.parquet_schema(), [column]);
        let reader = builder.with_projection(mask).build()?;

        for batch in reader {
            let batch = batch.with_context(|| format!("{}", file.path.display()))?;
            let ids = batch
                .column(0)
                .as_any()
                .downcast_ref::<UInt32Array>()
                .with_context(|| {
                    format!("{}: `sample_idx` is not a u32 column", file.path.display())
                })?;
            for &id in ids.values().iter() {
                let (word, bit) = (id as usize / 64, id % 64);
                if word >= seen.len() {
                    seen.resize(word + 1, 0);
                }
                if seen[word] >> bit & 1 == 0 {
                    seen[word] |= 1 << bit;
                    distinct += 1;
                    if distinct > header_sample_count {
                        bail!(
                            "the companion files contain more distinct sample_idx values than the VCF header has samples ({header_sample_count}); \
                             the VCF may be a subset of the exported samples, or the companions belong to a different export"
                        );
                    }
                }
            }
            if distinct == header_sample_count {
                break 'files;
            }
        }
    }

    if distinct < header_sample_count {
        bail!(
            "the companion files contain only {distinct} of {header_sample_count} sample ids, so \
             sample_idx cannot be mapped to VCF columns by inference (samples without masked cells \
             are invisible); pass --sample-map <sample_map.parquet> from the varoco store"
        );
    }

    let max_id = seen
        .iter()
        .rposition(|&w| w != 0)
        .map(|w| w * 64 + 63 - seen[w].leading_zeros() as usize);
    let mut columns = vec![ABSENT; max_id.map_or(0, |m| m + 1)];
    let mut next = 0u32;
    for (w, &word) in seen.iter().enumerate() {
        let mut bits = word;
        while bits != 0 {
            let b = bits.trailing_zeros() as usize;
            columns[w * 64 + b] = next;
            next += 1;
            bits &= bits - 1;
        }
    }
    Ok(SampleColumnMap { columns })
}

/// Builds the exact mapping from the store's `sample_map.parquet` (`sample_idx` UINT_32,
/// `sample_name` UTF8): each VCF header sample name is looked up in the map.
pub fn from_sample_map(path: &Path, header_names: &[String]) -> Result<SampleColumnMap> {
    let ctx = || format!("{}", path.display());
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new_with_options(
        file,
        ArrowReaderOptions::new().with_skip_arrow_metadata(true),
    )
    .with_context(|| format!("failed to read {}", path.display()))?;
    let idx_col = column_index(&builder, "sample_idx").with_context(ctx)?;
    let name_col = column_index(&builder, "sample_name").with_context(ctx)?;
    let mask = ProjectionMask::leaves(builder.parquet_schema(), [idx_col, name_col]);
    let reader = builder.with_projection(mask).build()?;

    let mut by_name: HashMap<String, u32> = HashMap::new();
    for batch in reader {
        let batch = batch.with_context(ctx)?;
        // Projection keeps file column order, whichever order the two were requested in.
        let (idx_pos, name_pos) = if idx_col < name_col { (0, 1) } else { (1, 0) };
        let ids = batch
            .column(idx_pos)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .with_context(|| format!("{}: `sample_idx` is not a u32 column", path.display()))?;
        let names = batch
            .column(name_pos)
            .as_any()
            .downcast_ref::<StringArray>()
            .with_context(|| format!("{}: `sample_name` is not a string column", path.display()))?;
        for i in 0..batch.num_rows() {
            let name = names.value(i);
            if by_name.insert(name.to_string(), ids.value(i)).is_some() {
                bail!(
                    "{}: sample name {name:?} appears more than once",
                    path.display()
                );
            }
        }
    }

    let mut assigned: Vec<(u32, usize)> = Vec::with_capacity(header_names.len());
    for (column, name) in header_names.iter().enumerate() {
        let Some(&id) = by_name.get(name) else {
            bail!(
                "VCF sample {name:?} is not in the sample map {}",
                path.display()
            );
        };
        assigned.push((id, column));
    }
    let max_id = assigned.iter().map(|&(id, _)| id).max();
    let mut columns = vec![ABSENT; max_id.map_or(0, |m| m as usize + 1)];
    for (id, column) in assigned {
        if columns[id as usize] != ABSENT {
            bail!("sample_idx {id} is used by more than one VCF sample (duplicate sample names in the VCF header?)");
        }
        columns[id as usize] = column as u32;
    }
    Ok(SampleColumnMap { columns })
}

/// Index of the top-level leaf column called `name`.
fn column_index<T: parquet::file::reader::ChunkReader>(
    builder: &ParquetRecordBatchReaderBuilder<T>,
    name: &str,
) -> Result<usize> {
    builder
        .parquet_schema()
        .columns()
        .iter()
        .position(|c| c.path().parts().len() == 1 && c.name() == name)
        .with_context(|| format!("missing column `{name}`"))
}

#[cfg(test)]
mod tests {
    use super::super::test_support::{write_companion, write_sample_map, TestRow};
    use super::super::{open_companions, VarocoQc};
    use super::*;
    use std::path::PathBuf;

    const V: VarocoQc = VarocoQc {
        min_dp: 10,
        min_gq: 20,
    };

    fn rows(base: u32, ids: &[u32]) -> Vec<TestRow> {
        ids.iter()
            .enumerate()
            .map(|(i, &sample_idx)| TestRow {
                chrom: "chr22",
                pos: base + i as u32,
                ref_allele: "A",
                alt: "G",
                sample_idx,
                gt_before: "0/1",
                fail_dp: true,
                fail_gq: false,
            })
            .collect()
    }

    fn set_of(dir: &Path, files: &[&[u32]]) -> CompanionSet {
        let paths: Vec<PathBuf> = files
            .iter()
            .enumerate()
            .map(|(i, ids)| {
                let path = dir.join(format!("{i}.qc.parquet"));
                write_companion(&path, &rows(100 * (i as u32 + 1), ids), 10, 20, 2);
                path
            })
            .collect();
        open_companions(&paths, V).unwrap()
    }

    #[test]
    fn infer_sorts_distinct_ids_to_columns() {
        let dir = tempfile::tempdir().unwrap();
        let set = set_of(dir.path(), &[&[9, 5, 2, 5]]);
        let map = infer(&set, 3).unwrap();
        assert_eq!(map.column(2), Some(0));
        assert_eq!(map.column(5), Some(1));
        assert_eq!(map.column(9), Some(2));
        assert_eq!(map.column(7), None);
        assert_eq!(map.column(1000), None);
    }

    #[test]
    fn infer_reads_later_files_when_needed() {
        let dir = tempfile::tempdir().unwrap();
        let set = set_of(dir.path(), &[&[4], &[1]]);
        let map = infer(&set, 2).unwrap();
        assert_eq!(map.column(1), Some(0));
        assert_eq!(map.column(4), Some(1));
    }

    #[test]
    fn infer_stops_once_all_ids_are_seen() {
        let dir = tempfile::tempdir().unwrap();
        let mut set = set_of(dir.path(), &[&[4, 1], &[1]]);
        // The second file is never opened, so removing it must not matter.
        std::fs::remove_file(&set.files[1].path).unwrap();
        set.files.truncate(2);
        assert_eq!(infer(&set, 2).unwrap().column(4), Some(1));
    }

    #[test]
    fn infer_too_many_ids_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let set = set_of(dir.path(), &[&[1, 2, 3]]);
        let err = format!("{:#}", infer(&set, 2).unwrap_err());
        assert!(err.contains("more"), "{err}");
    }

    #[test]
    fn infer_too_few_ids_suggests_sample_map() {
        let dir = tempfile::tempdir().unwrap();
        let set = set_of(dir.path(), &[&[1]]);
        let err = format!("{:#}", infer(&set, 2).unwrap_err());
        assert!(err.contains("--sample-map"), "{err}");
        assert!(err.contains("1 of 2"), "{err}");
    }

    #[test]
    fn sample_map_maps_by_name() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sample_map.parquet");
        write_sample_map(&path, &[(0, "a"), (7, "b"), (3, "c")]);
        let header: Vec<String> = ["c", "a", "b"].iter().map(|s| s.to_string()).collect();
        let map = from_sample_map(&path, &header).unwrap();
        assert_eq!(map.column(3), Some(0));
        assert_eq!(map.column(0), Some(1));
        assert_eq!(map.column(7), Some(2));
        assert_eq!(map.column(1), None);
    }

    #[test]
    fn sample_map_missing_name_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sample_map.parquet");
        write_sample_map(&path, &[(0, "a"), (1, "b")]);
        let header: Vec<String> = ["a", "z"].iter().map(|s| s.to_string()).collect();
        let err = format!("{:#}", from_sample_map(&path, &header).unwrap_err());
        assert!(err.contains("z"), "{err}");
    }

    #[test]
    fn sample_map_duplicate_name_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sample_map.parquet");
        write_sample_map(&path, &[(0, "a"), (1, "a")]);
        let header = vec!["a".to_string()];
        let err = format!("{:#}", from_sample_map(&path, &header).unwrap_err());
        assert!(err.contains("more than once"), "{err}");
    }
}
