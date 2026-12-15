//! Writers for varoco-shaped test files, shared by the `varoco_qc` unit tests.

use arrow_array::{ArrayRef, BooleanArray, RecordBatch, StringArray, UInt32Array};
use arrow_schema::{DataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::metadata::KeyValue;
use parquet::file::properties::{EnabledStatistics, WriterProperties};
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

/// One masked genotype cell as varoco writes it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct TestRow {
    pub chrom: &'static str,
    pub pos: u32,
    pub ref_allele: &'static str,
    pub alt: &'static str,
    pub sample_idx: u32,
    pub gt_before: &'static str,
    pub fail_dp: bool,
    pub fail_gq: bool,
}

fn companion_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("chrom", DataType::Utf8, false),
        Field::new("pos", DataType::UInt32, false),
        Field::new("ref", DataType::Utf8, false),
        Field::new("alt", DataType::Utf8, false),
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("gt_before", DataType::Utf8, false),
        Field::new("fail_dp", DataType::Boolean, false),
        Field::new("fail_gq", DataType::Boolean, false),
    ]))
}

fn companion_batch(rows: &[TestRow]) -> RecordBatch {
    let strings = |f: fn(&TestRow) -> &'static str| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(rows.iter().map(f)))
    };
    let columns: Vec<ArrayRef> = vec![
        strings(|r| r.chrom),
        Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.pos))),
        strings(|r| r.ref_allele),
        strings(|r| r.alt),
        Arc::new(UInt32Array::from_iter_values(
            rows.iter().map(|r| r.sample_idx),
        )),
        strings(|r| r.gt_before),
        Arc::new(BooleanArray::from(
            rows.iter().map(|r| r.fail_dp).collect::<Vec<_>>(),
        )),
        Arc::new(BooleanArray::from(
            rows.iter().map(|r| r.fail_gq).collect::<Vec<_>>(),
        )),
    ];
    RecordBatch::try_new(companion_schema(), columns).unwrap()
}

/// Writes a varoco-shaped `qc.parquet`: the eight companion columns, zstd, the
/// `varoco.{version,qc.min_dp,qc.min_gq}` metadata, and at most `rows_per_group`
/// rows per row group. No rows still yields a valid file with the schema.
pub(crate) fn write_companion(
    path: &Path,
    rows: &[TestRow],
    min_dp: u32,
    min_gq: u32,
    rows_per_group: usize,
) {
    write_companion_with_schema(
        path,
        companion_schema(),
        rows,
        min_dp,
        min_gq,
        rows_per_group,
    );
}

/// Like [`write_companion`] but without row-group statistics, to exercise readers'
/// fallback of scanning the data.
pub(crate) fn write_companion_no_stats(path: &Path, rows: &[TestRow], rows_per_group: usize) {
    write_impl(
        path,
        companion_schema(),
        rows,
        10,
        20,
        rows_per_group,
        EnabledStatistics::None,
    );
}

/// Like [`write_companion`] but with an explicit schema, for files missing a column.
/// Only the columns named in `schema` are written.
pub(crate) fn write_companion_with_schema(
    path: &Path,
    schema: Arc<Schema>,
    rows: &[TestRow],
    min_dp: u32,
    min_gq: u32,
    rows_per_group: usize,
) {
    write_impl(
        path,
        schema,
        rows,
        min_dp,
        min_gq,
        rows_per_group,
        EnabledStatistics::Page,
    );
}

fn write_impl(
    path: &Path,
    schema: Arc<Schema>,
    rows: &[TestRow],
    min_dp: u32,
    min_gq: u32,
    rows_per_group: usize,
    statistics: EnabledStatistics,
) {
    let kv = |k: &str, v: String| KeyValue::new(k.to_string(), v);
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(Default::default()))
        .set_statistics_enabled(statistics)
        .set_max_row_group_row_count(Some(rows_per_group.max(1)))
        .set_key_value_metadata(Some(vec![
            kv("varoco.version", "0.4.0 (test)".to_string()),
            kv("varoco.qc.min_dp", min_dp.to_string()),
            kv("varoco.qc.min_gq", min_gq.to_string()),
        ]))
        .build();
    let file = File::create(path).unwrap();
    let mut writer = ArrowWriter::try_new(file, schema.clone(), Some(props)).unwrap();
    for chunk in rows.chunks(rows_per_group.max(1)) {
        let full = companion_batch(chunk);
        let indices: Vec<usize> = schema
            .fields()
            .iter()
            .map(|f| full.schema().index_of(f.name()).unwrap())
            .collect();
        writer.write(&full.project(&indices).unwrap()).unwrap();
        writer.flush().unwrap();
    }
    writer.close().unwrap();
}

/// Writes a store `sample_map.parquet`: `sample_idx` u32, `sample_name` utf8.
pub(crate) fn write_sample_map(path: &Path, entries: &[(u32, &str)]) {
    let schema = Arc::new(Schema::new(vec![
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("sample_name", DataType::Utf8, false),
    ]));
    let columns: Vec<ArrayRef> = vec![
        Arc::new(UInt32Array::from_iter_values(entries.iter().map(|e| e.0))),
        Arc::new(StringArray::from_iter_values(entries.iter().map(|e| e.1))),
    ];
    let batch = RecordBatch::try_new(schema.clone(), columns).unwrap();
    let file = File::create(path).unwrap();
    let mut writer = ArrowWriter::try_new(file, schema, None).unwrap();
    writer.write(&batch).unwrap();
    writer.close().unwrap();
}
