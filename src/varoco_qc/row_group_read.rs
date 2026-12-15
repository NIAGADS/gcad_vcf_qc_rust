//! Reading companion row groups in one sequential read each.
//!
//! The arrow reader fetches every page of a column chunk from the file on its own (a seek
//! and a small buffered read per page). On the S3 mount each of those is a round trip, so a
//! row group took seconds to read although the mount streams a whole file at over 100 MB/s.
//! The companion reader therefore reads the byte range of each row group it needs with one
//! read and decodes it from memory through [`RangeChunk`].

use anyhow::{Context, Result};
use bytes::{Buf, Bytes};
use parquet::errors::ParquetError;
use parquet::file::metadata::RowGroupMetaData;
use parquet::file::reader::{ChunkReader, Length};
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::Path;

/// One row group to read: its byte range in the file `file` (an index into the companion list).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RowGroupRead {
    pub file: usize,
    pub row_group: usize,
    pub start: u64,
    pub len: usize,
}

/// Start and length of the smallest byte range holding the column chunks `leaves` of `meta`
/// (each chunk from its dictionary page, when it has one, to its end).
pub(crate) fn row_group_span(meta: &RowGroupMetaData, leaves: &[usize]) -> (u64, usize) {
    let mut start = u64::MAX;
    let mut end = 0u64;
    for &leaf in leaves {
        let (s, len) = meta.column(leaf).byte_range();
        start = start.min(s);
        end = end.max(s + len);
    }
    if start > end {
        return (0, 0);
    }
    (start, (end - start) as usize)
}

/// Reads `len` bytes at `start` of `file` (opened from `path`) with one read, into `buf`
/// (a buffer to reuse; its contents are discarded).
pub(crate) fn read_range(
    file: &File,
    path: &Path,
    start: u64,
    len: usize,
    mut buf: Vec<u8>,
) -> Result<Bytes> {
    buf.clear();
    buf.resize(len, 0);
    file.read_exact_at(&mut buf, start).with_context(|| {
        format!(
            "failed to read {len} bytes at offset {start} of {}",
            path.display()
        )
    })?;
    Ok(Bytes::from(buf))
}

/// The buffer behind `bytes`, for reuse, when nothing else holds it. Reusing the prefetch
/// buffers instead of freeing them keeps glibc from raising its mmap threshold to their size,
/// after which it kept the freed per-record buffers of the main thread (+230 MB peak RSS on
/// a benchmark slice).
pub(crate) fn reclaim(bytes: Bytes) -> Option<Vec<u8>> {
    bytes.try_into_mut().ok().map(Vec::from)
}

/// A byte range of a Parquet file held in memory, served at its file offsets. A request
/// outside the range is an error: the plan read the wrong range, and reading elsewhere
/// would hide that.
pub(crate) struct RangeChunk {
    base: u64,
    bytes: Bytes,
    file_len: u64,
}

impl RangeChunk {
    pub(crate) fn new(base: u64, bytes: Bytes, file_len: u64) -> Self {
        Self {
            base,
            bytes,
            file_len,
        }
    }

    /// Offset of `start` into the bytes held, when `start..start + len` lies inside them.
    fn local(&self, start: u64, len: usize) -> parquet::errors::Result<usize> {
        let held_end = self.base + self.bytes.len() as u64;
        if start < self.base || start + len as u64 > held_end {
            return Err(ParquetError::General(format!(
                "read of {len} bytes at offset {start} is outside the prefetched range {}..{held_end}",
                self.base
            )));
        }
        Ok((start - self.base) as usize)
    }
}

impl Length for RangeChunk {
    fn len(&self) -> u64 {
        self.file_len
    }
}

impl ChunkReader for RangeChunk {
    type T = bytes::buf::Reader<Bytes>;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        // A reader needs at least one byte to read.
        let at = self.local(start, 1)?;
        Ok(self.bytes.slice(at..).reader())
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        let at = self.local(start, length)?;
        Ok(self.bytes.slice(at..at + length))
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_support::{write_companion, TestRow};
    use super::*;
    use parquet::file::reader::{ChunkReader, Length};
    use parquet::file::serialized_reader::SerializedFileReader;
    use parquet::file::reader::FileReader;
    use std::io::Read;

    #[test]
    fn range_chunk_serves_only_its_range() {
        let data = Bytes::from((0u8..50).collect::<Vec<_>>());
        let chunk = RangeChunk::new(100, data.clone(), 1_000);
        assert_eq!(chunk.len(), 1_000);
        assert_eq!(chunk.get_bytes(110, 10).unwrap(), data.slice(10..20));
        assert_eq!(chunk.get_bytes(100, 50).unwrap(), data);
        let mut rest = Vec::new();
        chunk.get_read(140).unwrap().read_to_end(&mut rest).unwrap();
        assert_eq!(rest, (40u8..50).collect::<Vec<_>>());
        // Outside the range held: an error naming the offset, never a read from elsewhere.
        let before = chunk.get_bytes(90, 5).unwrap_err().to_string();
        assert!(before.contains("90"), "{before}");
        assert!(chunk.get_bytes(140, 20).is_err());
        assert!(chunk.get_read(150).is_err());
        assert!(chunk.get_read(99).is_err());
    }

    fn row(pos: u32, sample_idx: u32) -> TestRow {
        TestRow {
            chrom: "chr22",
            pos,
            ref_allele: "A",
            alt: "G",
            sample_idx,
            gt_before: "0/1",
            fail_dp: true,
            fail_gq: false,
        }
    }

    #[test]
    fn row_group_span_covers_every_projected_column() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("c.qc.parquet");
        let rows: Vec<TestRow> = (0..8).map(|i| row(100 + i, i)).collect();
        write_companion(&path, &rows, 10, 20, 2);
        let reader = SerializedFileReader::new(File::open(&path).unwrap()).unwrap();
        let meta = reader.metadata();
        assert_eq!(meta.num_row_groups(), 4);
        let descr = meta.file_metadata().schema_descr();
        let leaves: Vec<usize> = (0..descr.num_columns())
            .filter(|&i| descr.column(i).name() != "chrom")
            .collect();
        assert_eq!(leaves.len(), 7);
        for rg in 0..meta.num_row_groups() {
            let group = meta.row_group(rg);
            let (start, len) = row_group_span(group, &leaves);
            let end = start + len as u64;
            let ranges: Vec<(u64, u64)> = leaves
                .iter()
                .map(|&i| {
                    let (s, l) = group.column(i).byte_range();
                    (s, s + l)
                })
                .collect();
            for &(s, e) in &ranges {
                assert!(start <= s && e <= end, "row group {rg}: column {s}..{e} outside {start}..{end}");
            }
            assert_eq!(start, ranges.iter().map(|r| r.0).min().unwrap());
            assert_eq!(end, ranges.iter().map(|r| r.1).max().unwrap());
        }
    }

    #[test]
    fn read_range_reads_the_bytes_asked_for() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ten.bin");
        std::fs::write(&path, b"0123456789").unwrap();
        let file = File::open(&path).unwrap();
        assert_eq!(&read_range(&file, &path, 3, 4, Vec::new()).unwrap()[..], b"3456");
        // A reused buffer keeps its allocation and holds only the new bytes.
        let mut buf = Vec::with_capacity(64);
        buf.extend_from_slice(b"stale data");
        let ptr = buf.as_ptr();
        let bytes = read_range(&file, &path, 0, 2, buf).unwrap();
        assert_eq!(&bytes[..], b"01");
        assert_eq!(bytes.as_ptr(), ptr);
    }

    #[test]
    fn reclaim_returns_the_buffer_only_when_nothing_else_holds_it() {
        let vec = vec![7u8; 1000];
        let ptr = vec.as_ptr();
        let bytes = Bytes::from(vec);
        let other = bytes.clone();
        assert!(reclaim(bytes).is_none());
        let back = reclaim(other).expect("unique now");
        assert_eq!(back.as_ptr(), ptr, "the same allocation, not a copy");
        assert_eq!(back.len(), 1000);
    }

    #[test]
    fn read_range_past_end_of_file_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ten.bin");
        std::fs::write(&path, b"0123456789").unwrap();
        let file = File::open(&path).unwrap();
        let err = format!("{:#}", read_range(&file, &path, 5, 10, Vec::new()).unwrap_err());
        assert!(err.contains("ten.bin"), "{err}");
        assert!(err.contains('5') && err.contains("10"), "{err}");
    }
}
