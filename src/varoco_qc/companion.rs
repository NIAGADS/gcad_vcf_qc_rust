//! Opening and validating the companion Parquet files written by `varoco-export --enable-qc`.

use super::VarocoQc;
use anyhow::{bail, Context, Result};
use arrow_array::{Array, StringArray, UInt32Array};
use parquet::arrow::arrow_reader::{
    ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReaderBuilder,
};
use parquet::arrow::ProjectionMask;
use parquet::basic::Type as PhysicalType;
use parquet::file::metadata::ParquetMetaData;
use parquet::file::statistics::Statistics;
use std::fs::File;
use std::path::{Path, PathBuf};

/// Columns every companion file must have, with their Parquet physical types.
const REQUIRED_COLUMNS: [(&str, PhysicalType); 8] = [
    ("chrom", PhysicalType::BYTE_ARRAY),
    ("pos", PhysicalType::INT32),
    ("ref", PhysicalType::BYTE_ARRAY),
    ("alt", PhysicalType::BYTE_ARRAY),
    ("sample_idx", PhysicalType::INT32),
    ("gt_before", PhysicalType::BYTE_ARRAY),
    ("fail_dp", PhysicalType::BOOLEAN),
    ("fail_gq", PhysicalType::BOOLEAN),
];

/// One validated companion file.
#[derive(Debug, Clone)]
pub struct CompanionFile {
    pub path: PathBuf,
    /// The `varoco.version` key-value metadata; `None` when the file does not carry it.
    pub version: Option<String>,
    /// Number of masked cells (rows) in the file.
    pub rows: u64,
    /// Position of the first row, `None` for a file with no rows.
    pub first_pos: Option<u32>,
    /// Position of the last row, `None` for a file with no rows.
    pub last_pos: Option<u32>,
}

/// The validated companion files, in the order they must be read.
#[derive(Debug, Clone)]
pub struct CompanionSet {
    pub files: Vec<CompanionFile>,
    /// The single chromosome all rows are on; `None` only when every file is empty.
    pub chrom: Option<String>,
    pub total_rows: u64,
}

/// Opens each companion file, checks it against the header thresholds in `varoco`, and
/// checks the set is one chromosome in non-decreasing position order across files.
///
/// Only footers are read, except that a row group without min/max statistics has its
/// `pos`/`chrom` column read when it is the first or last non-empty row group.
pub fn open_companions(paths: &[PathBuf], varoco: VarocoQc) -> Result<CompanionSet> {
    let mut files: Vec<CompanionFile> = Vec::with_capacity(paths.len());
    let mut chrom: Option<(String, &Path)> = None;
    let mut prev: Option<(u32, &Path)> = None;
    let mut total_rows = 0u64;

    for path in paths {
        let info = open_one(path, varoco).with_context(|| format!("{}", path.display()))?;
        if let Some(file_chrom) = info.chrom {
            match &chrom {
                Some((seen, seen_in)) if *seen != file_chrom => bail!(
                    "companion files are on different chromosomes: {} has {} but {} has {}",
                    seen_in.display(),
                    seen,
                    path.display(),
                    file_chrom
                ),
                Some(_) => {}
                None => chrom = Some((file_chrom, path)),
            }
        }
        if let (Some(first), Some(last)) = (info.file.first_pos, info.file.last_pos) {
            if let Some((prev_last, prev_path)) = prev {
                if first < prev_last {
                    bail!(
                        "companion files are out of order: {} ends at position {} but {} starts at position {}",
                        prev_path.display(),
                        prev_last,
                        path.display(),
                        first
                    );
                }
            }
            prev = Some((last, path));
        }
        total_rows += info.file.rows;
        files.push(info.file);
    }

    Ok(CompanionSet {
        files,
        chrom: chrom.map(|(c, _)| c),
        total_rows,
    })
}

struct OpenedFile {
    file: CompanionFile,
    chrom: Option<String>,
}

fn open_one(path: &Path, varoco: VarocoQc) -> Result<OpenedFile> {
    let reader_meta = ArrowReaderMetadata::load(
        &File::open(path).context("failed to open file")?,
        ArrowReaderOptions::new().with_skip_arrow_metadata(true),
    )
    .context("not a readable Parquet file")?;
    let meta = reader_meta.metadata();

    check_threshold(meta, "varoco.qc.min_dp", varoco.min_dp)?;
    check_threshold(meta, "varoco.qc.min_gq", varoco.min_gq)?;
    let columns = check_columns(meta)?;

    let (chrom, first_pos, last_pos) = row_group_summary(path, meta, columns.chrom, columns.pos)?;
    Ok(OpenedFile {
        file: CompanionFile {
            path: path.to_path_buf(),
            version: key_value(meta, "varoco.version").map(str::to_owned),
            rows: meta.file_metadata().num_rows().max(0) as u64,
            first_pos,
            last_pos,
        },
        chrom,
    })
}

fn key_value<'a>(meta: &'a ParquetMetaData, key: &str) -> Option<&'a str> {
    meta.file_metadata()
        .key_value_metadata()
        .and_then(|kvs| kvs.iter().find(|kv| kv.key == key))
        .and_then(|kv| kv.value.as_deref())
}

fn check_threshold(meta: &ParquetMetaData, key: &str, expected: i32) -> Result<()> {
    let value = key_value(meta, key);
    let Some(value) = value else {
        bail!("missing key-value metadata `{key}`");
    };
    let parsed: i32 = value
        .trim()
        .parse()
        .with_context(|| format!("`{key}` is not an integer: {value:?}"))?;
    if parsed != expected {
        bail!("`{key}` is {parsed} but the VCF header says {expected}");
    }
    Ok(())
}

struct ColumnIndexes {
    chrom: usize,
    pos: usize,
}

fn check_columns(meta: &ParquetMetaData) -> Result<ColumnIndexes> {
    let descr = meta.file_metadata().schema_descr();
    let mut chrom = 0;
    let mut pos = 0;
    for (name, physical) in REQUIRED_COLUMNS {
        let Some(index) = descr
            .columns()
            .iter()
            .position(|c| c.path().parts().len() == 1 && c.name() == name)
        else {
            bail!("missing column `{name}`");
        };
        let actual = descr.column(index).physical_type();
        if actual != physical {
            bail!("column `{name}` has physical type {actual} but {physical} is expected");
        }
        match name {
            "chrom" => chrom = index,
            "pos" => pos = index,
            _ => {}
        }
    }
    Ok(ColumnIndexes { chrom, pos })
}

/// Returns `(chrom, first_pos, last_pos)` over the non-empty row groups.
fn row_group_summary(
    path: &Path,
    meta: &ParquetMetaData,
    chrom_col: usize,
    pos_col: usize,
) -> Result<(Option<String>, Option<u32>, Option<u32>)> {
    let non_empty: Vec<usize> = (0..meta.num_row_groups())
        .filter(|&i| meta.row_group(i).num_rows() > 0)
        .collect();
    let (Some(&first_rg), Some(&last_rg)) = (non_empty.first(), non_empty.last()) else {
        return Ok((None, None, None));
    };

    let mut chrom: Option<String> = None;
    for &rg in &non_empty {
        let stats = meta.row_group(rg).column(chrom_col).statistics();
        let rg_chrom = match stats {
            Some(Statistics::ByteArray(s)) if s.min_opt().is_some() && s.max_opt().is_some() => {
                let min = utf8(s.min_opt().unwrap().data())?;
                let max = utf8(s.max_opt().unwrap().data())?;
                if min != max {
                    bail!("row group {rg} spans several chromosomes ({min} .. {max})");
                }
                min
            }
            _ if rg == first_rg || rg == last_rg => read_chrom(path, rg, chrom_col)?,
            _ => continue,
        };
        match &chrom {
            Some(seen) if *seen != rg_chrom => {
                bail!("rows span several chromosomes ({seen} and {rg_chrom})")
            }
            Some(_) => {}
            None => chrom = Some(rg_chrom),
        }
    }

    let first_pos = match meta.row_group(first_rg).column(pos_col).statistics() {
        Some(Statistics::Int32(s)) if s.min_opt().is_some() => *s.min_opt().unwrap() as u32,
        _ => read_pos(path, first_rg, pos_col, false)?,
    };
    let last_pos = match meta.row_group(last_rg).column(pos_col).statistics() {
        Some(Statistics::Int32(s)) if s.max_opt().is_some() => *s.max_opt().unwrap() as u32,
        _ => read_pos(path, last_rg, pos_col, true)?,
    };
    Ok((chrom, Some(first_pos), Some(last_pos)))
}

fn utf8(bytes: &[u8]) -> Result<String> {
    Ok(std::str::from_utf8(bytes)
        .context("chrom is not valid UTF-8")?
        .to_string())
}

/// Reads one column of one row group into batches.
fn read_column(
    path: &Path,
    row_group: usize,
    column: usize,
) -> Result<parquet::arrow::arrow_reader::ParquetRecordBatchReader> {
    let file = File::open(path).context("failed to reopen file")?;
    let builder = ParquetRecordBatchReaderBuilder::try_new_with_options(
        file,
        ArrowReaderOptions::new().with_skip_arrow_metadata(true),
    )?;
    let mask = ProjectionMask::leaves(builder.parquet_schema(), [column]);
    Ok(builder
        .with_row_groups(vec![row_group])
        .with_projection(mask)
        .build()?)
}

/// The single chromosome of a row group, read from the data.
fn read_chrom(path: &Path, row_group: usize, column: usize) -> Result<String> {
    let mut found: Option<String> = None;
    for batch in read_column(path, row_group, column)? {
        let batch = batch?;
        let values = batch
            .column(0)
            .as_any()
            .downcast_ref::<StringArray>()
            .context("`chrom` is not a string column")?;
        for i in 0..values.len() {
            let value = values.value(i);
            match &found {
                Some(seen) if seen != value => {
                    bail!("row group {row_group} spans several chromosomes ({seen} and {value})")
                }
                Some(_) => {}
                None => found = Some(value.to_string()),
            }
        }
    }
    found.with_context(|| format!("row group {row_group} has no rows"))
}

/// The first or last `pos` of a row group, read from the data.
fn read_pos(path: &Path, row_group: usize, column: usize, last: bool) -> Result<u32> {
    let mut found: Option<u32> = None;
    for batch in read_column(path, row_group, column)? {
        let batch = batch?;
        let values = batch
            .column(0)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .context("`pos` is not a u32 column")?;
        if values.is_empty() {
            continue;
        }
        let candidate = if last {
            values.value(values.len() - 1)
        } else {
            values.value(0)
        };
        found = Some(candidate);
        if !last {
            break;
        }
    }
    found.with_context(|| format!("row group {row_group} has no rows"))
}

#[cfg(test)]
mod tests {
    use super::super::test_support::{
        write_companion, write_companion_no_stats, write_companion_with_schema, TestRow,
    };
    use super::*;
    use arrow_schema::{DataType, Field, Schema};
    use std::path::Path;
    use std::sync::Arc;

    const V: VarocoQc = VarocoQc {
        min_dp: 10,
        min_gq: 20,
    };

    fn row(chrom: &'static str, pos: u32, sample_idx: u32) -> TestRow {
        TestRow {
            chrom,
            pos,
            ref_allele: "A",
            alt: "G",
            sample_idx,
            gt_before: "0/1",
            fail_dp: true,
            fail_gq: false,
        }
    }

    fn write(dir: &Path, name: &str, rows: &[TestRow]) -> PathBuf {
        let path = dir.join(name);
        write_companion(&path, rows, 10, 20, 2);
        path
    }

    #[test]
    fn valid_shards_open() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "a.qc.parquet",
            &[
                row("chr22", 100, 1),
                row("chr22", 100, 4),
                row("chr22", 250, 2),
            ],
        );
        let b = write(
            dir.path(),
            "b.qc.parquet",
            &[row("chr22", 300, 1), row("chr22", 900, 3)],
        );
        let set = open_companions(&[a.clone(), b.clone()], V).unwrap();
        assert_eq!(set.total_rows, 5);
        assert_eq!(set.chrom.as_deref(), Some("chr22"));
        assert_eq!(set.files.len(), 2);
        assert_eq!(set.files[0].path, a);
        assert_eq!(set.files[0].rows, 3);
        assert_eq!(
            (set.files[0].first_pos, set.files[0].last_pos),
            (Some(100), Some(250))
        );
        assert_eq!(set.files[1].path, b);
        assert_eq!(
            (set.files[1].first_pos, set.files[1].last_pos),
            (Some(300), Some(900))
        );
    }

    #[test]
    fn varoco_version_is_read_from_metadata() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(dir.path(), "a.qc.parquet", &[row("chr22", 100, 1)]);
        let set = open_companions(&[a], V).unwrap();
        assert_eq!(set.files[0].version.as_deref(), Some("0.4.0 (test)"));
    }

    #[test]
    fn empty_file_is_valid() {
        let dir = tempfile::tempdir().unwrap();
        let empty = write(dir.path(), "empty.qc.parquet", &[]);
        let set = open_companions(&[empty], V).unwrap();
        assert_eq!(set.total_rows, 0);
        assert_eq!(set.chrom, None);
        assert_eq!(set.files[0].rows, 0);
        assert_eq!(set.files[0].first_pos, None);
        assert_eq!(set.files[0].last_pos, None);
    }

    #[test]
    fn empty_shard_between_data_shards_is_skipped_in_ordering() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(dir.path(), "a.qc.parquet", &[row("chr22", 100, 1)]);
        let empty = write(dir.path(), "b.qc.parquet", &[]);
        let c = write(dir.path(), "c.qc.parquet", &[row("chr22", 200, 1)]);
        let set = open_companions(&[a, empty, c], V).unwrap();
        assert_eq!(set.total_rows, 2);
        assert_eq!(set.chrom.as_deref(), Some("chr22"));
    }

    #[test]
    fn positions_span_many_row_groups() {
        let dir = tempfile::tempdir().unwrap();
        let rows: Vec<TestRow> = (0..7).map(|i| row("chr22", 100 + 10 * i, 1)).collect();
        let path = dir.path().join("many.qc.parquet");
        write_companion(&path, &rows, 10, 20, 2);
        let set = open_companions(&[path], V).unwrap();
        assert_eq!(set.total_rows, 7);
        assert_eq!(
            (set.files[0].first_pos, set.files[0].last_pos),
            (Some(100), Some(160))
        );
    }

    #[test]
    fn missing_statistics_fall_back_to_reading_data() {
        let dir = tempfile::tempdir().unwrap();
        let rows: Vec<TestRow> = (0..7).map(|i| row("chr22", 100 + 10 * i, 1)).collect();
        let path = dir.path().join("nostats.qc.parquet");
        write_companion_no_stats(&path, &rows, 3);
        let set = open_companions(&[path], V).unwrap();
        assert_eq!(set.total_rows, 7);
        assert_eq!(set.chrom.as_deref(), Some("chr22"));
        assert_eq!(
            (set.files[0].first_pos, set.files[0].last_pos),
            (Some(100), Some(160))
        );
    }

    #[test]
    fn metadata_threshold_mismatch_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.qc.parquet");
        write_companion(&path, &[row("chr22", 100, 1)], 5, 20, 2);
        let err = format!("{:#}", open_companions(std::slice::from_ref(&path), V).unwrap_err());
        assert!(err.contains("varoco.qc.min_dp"), "{err}");
        assert!(err.contains("a.qc.parquet"), "{err}");

        let path = dir.path().join("b.qc.parquet");
        write_companion(&path, &[row("chr22", 100, 1)], 10, 25, 2);
        let err = format!("{:#}", open_companions(&[path], V).unwrap_err());
        assert!(err.contains("varoco.qc.min_gq"), "{err}");
    }

    #[test]
    fn missing_metadata_key_is_error() {
        use parquet::arrow::ArrowWriter;
        use parquet::file::metadata::KeyValue;
        use parquet::file::properties::WriterProperties;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("nokv.qc.parquet");
        let schema = Arc::new(Schema::new(vec![Field::new(
            "pos",
            DataType::UInt32,
            false,
        )]));
        let props = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "varoco.qc.min_dp".into(),
                "10".to_string(),
            )]))
            .build();
        let file = std::fs::File::create(&path).unwrap();
        ArrowWriter::try_new(file, schema, Some(props))
            .unwrap()
            .close()
            .unwrap();
        let err = format!("{:#}", open_companions(&[path], V).unwrap_err());
        assert!(err.contains("nokv.qc.parquet"), "{err}");
        assert!(err.contains("varoco.qc.min_gq"), "{err}");
    }

    #[test]
    fn missing_column_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("nogq.qc.parquet");
        let schema = Arc::new(Schema::new(vec![
            Field::new("chrom", DataType::Utf8, false),
            Field::new("pos", DataType::UInt32, false),
            Field::new("ref", DataType::Utf8, false),
            Field::new("alt", DataType::Utf8, false),
            Field::new("sample_idx", DataType::UInt32, false),
            Field::new("gt_before", DataType::Utf8, false),
            Field::new("fail_dp", DataType::Boolean, false),
        ]));
        write_companion_with_schema(&path, schema, &[row("chr22", 100, 1)], 10, 20, 2);
        let err = format!("{:#}", open_companions(&[path], V).unwrap_err());
        assert!(err.contains("nogq.qc.parquet"), "{err}");
        assert!(err.contains("fail_gq"), "{err}");
    }

    #[test]
    fn wrong_column_type_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("badtype.qc.parquet");
        let schema = Arc::new(Schema::new(vec![
            Field::new("chrom", DataType::Utf8, false),
            Field::new("pos", DataType::Utf8, false),
            Field::new("ref", DataType::Utf8, false),
            Field::new("alt", DataType::Utf8, false),
            Field::new("sample_idx", DataType::UInt32, false),
            Field::new("gt_before", DataType::Utf8, false),
            Field::new("fail_dp", DataType::Boolean, false),
            Field::new("fail_gq", DataType::Boolean, false),
        ]));
        // Only the schema matters: zero rows keeps the writer from needing matching arrays.
        write_companion_with_schema(&path, schema, &[], 10, 20, 2);
        let err = format!("{:#}", open_companions(&[path], V).unwrap_err());
        assert!(err.contains("badtype.qc.parquet"), "{err}");
        assert!(err.contains("pos"), "{err}");
    }

    #[test]
    fn not_parquet_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("notparquet.qc.parquet");
        std::fs::write(&path, "this is not a parquet file\n").unwrap();
        let err = format!("{:#}", open_companions(&[path], V).unwrap_err());
        assert!(err.contains("notparquet.qc.parquet"), "{err}");
    }

    #[test]
    fn shards_out_of_order_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "shard0.qc.parquet",
            &[row("chr22", 100, 1), row("chr22", 500, 1)],
        );
        let b = write(dir.path(), "shard1.qc.parquet", &[row("chr22", 400, 1)]);
        let err = format!("{:#}", open_companions(&[a, b], V).unwrap_err());
        assert!(err.contains("shard0.qc.parquet"), "{err}");
        assert!(err.contains("shard1.qc.parquet"), "{err}");
    }

    #[test]
    fn equal_boundary_pos_is_allowed() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "a.qc.parquet",
            &[row("chr22", 100, 1), row("chr22", 500, 1)],
        );
        let b = write(
            dir.path(),
            "b.qc.parquet",
            &[row("chr22", 500, 2), row("chr22", 600, 1)],
        );
        assert!(open_companions(&[a, b], V).is_ok());
    }

    #[test]
    fn mixed_chrom_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(dir.path(), "a.qc.parquet", &[row("chr21", 100, 1)]);
        let b = write(dir.path(), "b.qc.parquet", &[row("chr22", 200, 1)]);
        let err = format!("{:#}", open_companions(&[a, b], V).unwrap_err());
        assert!(err.contains("chr21") && err.contains("chr22"), "{err}");
    }

    #[test]
    fn mixed_chrom_within_a_file_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "a.qc.parquet",
            &[row("chr21", 100, 1), row("chr22", 200, 1)],
        );
        let err = format!("{:#}", open_companions(&[a], V).unwrap_err());
        assert!(err.contains("a.qc.parquet"), "{err}");
    }
}
