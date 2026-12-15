//! Streams the masked cells of the companion Parquet files grouped by site.
//!
//! Companion rows are ordered by site (`pos`, then varoco's allele order for records
//! sharing a `pos`) and then by `sample_idx`. A background thread reads the files in
//! order and yields one [`SiteGroup`] per `(pos, ref, alt)`, in the same order, so the
//! consumer can merge them against VCF records without ever holding more than a few
//! sites in memory.

use super::row_group_read::{read_range, reclaim, row_group_span, RangeChunk, RowGroupRead};
use super::{CompanionFile, CompanionSet};
use anyhow::{anyhow, bail, Context, Result};
use arrow_array::{Array, BooleanArray, RecordBatch, StringArray, UInt32Array};
use bytes::Bytes;
use crossbeam_channel::{Receiver, Sender};
use parquet::arrow::arrow_reader::{
    ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReaderBuilder,
};
use parquet::arrow::ProjectionMask;
use parquet::file::metadata::ParquetMetaData;
use parquet::file::reader::ChunkReader;
use parquet::file::statistics::Statistics;
use std::any::Any;
use std::fs::File;
use std::path::PathBuf;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/// Sites buffered between the reader thread and the consumer. 256 was tried on a large
/// masked export: the job took as long as with 64, but the reader spent
/// twice as long reading and decoding (S3 mount) and the main thread waited for it longer.
pub const GROUP_CHANNEL_CAPACITY: usize = 64;

/// Row groups queued between the prefetch thread and the reader. With one queued, one being
/// read and one being decoded, a reader holds at most three row groups in memory (about
/// 70 MB with ~23 MB row groups).
pub const PREFETCH_ROW_GROUPS: usize = 1;

/// Row groups larger than this are decoded straight from the file instead (the reader then
/// fetches page by page, as before prefetching), so a file written with very large row groups
/// cannot make a reader hold several of them in memory.
pub const MAX_PREFETCH_BYTES: usize = 256 << 20;

/// Rows decoded per Arrow batch.
const BATCH_ROWS: usize = 32 * 1024;

/// Columns read from each file (`chrom` is validated when the set is opened).
const READ_COLUMNS: [&str; 7] = [
    "pos",
    "ref",
    "alt",
    "sample_idx",
    "gt_before",
    "fail_dp",
    "fail_gq",
];

/// One masked genotype cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MaskedCell {
    pub sample_idx: u32,
    /// Allele indices before masking; `-1` is a missing allele.
    pub gt_before: (i8, i8),
    pub fail_dp: bool,
    pub fail_gq: bool,
}

/// All masked cells of one site, in `sample_idx` order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteGroup {
    pub pos: u32,
    pub ref_allele: String,
    pub alt: String,
    pub cells: Vec<MaskedCell>,
}

/// Parses a `gt_before` value: two alleles joined by `/` or `|`, each `.` (-1) or an
/// integer in `0..=127`, at least one of them called. varoco only masks called genotypes, so
/// `./.` is invalid companion data (it would hide the cell from the completeness check).
pub fn parse_gt_before(text: &str) -> Result<(i8, i8)> {
    let Some(sep) = text.find(['/', '|']) else {
        bail!("invalid gt_before {text:?}: expected two alleles separated by '/' or '|'");
    };
    let first = parse_allele(&text[..sep]);
    let second = parse_allele(&text[sep + 1..]);
    match (first, second) {
        (Some(-1), Some(-1)) => bail!(
            "invalid gt_before {text:?}: no called allele (varoco only masks called genotypes)"
        ),
        (Some(a), Some(b)) => Ok((a, b)),
        _ => bail!("invalid gt_before {text:?}: alleles must be '.' or integers in 0..=127"),
    }
}

fn parse_allele(text: &str) -> Option<i8> {
    if text == "." {
        return Some(-1);
    }
    let bytes = text.as_bytes();
    if bytes.is_empty() || bytes.len() > 3 || !bytes.iter().all(u8::is_ascii_digit) {
        return None;
    }
    let value = bytes
        .iter()
        .fold(0u32, |acc, d| acc * 10 + u32::from(d - b'0'));
    i8::try_from(value).ok()
}

/// Receiving end of the background reader. Dropping it stops the reader.
pub struct SiteGroupStream {
    rx: Option<Receiver<Result<SiteGroup>>>,
    handle: Option<JoinHandle<()>>,
    done: bool,
}

impl Iterator for SiteGroupStream {
    type Item = Result<SiteGroup>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        match self.rx.as_ref()?.recv() {
            Ok(item) => {
                if item.is_err() {
                    self.done = true;
                }
                Some(item)
            }
            Err(_) => {
                // The reader hung up: a clean end of stream, unless it panicked.
                self.done = true;
                match self.handle.take()?.join() {
                    Ok(()) => None,
                    Err(payload) => Some(Err(anyhow!(
                        "companion reader thread panicked: {}",
                        panic_reason(payload)
                    ))),
                }
            }
        }
    }
}

fn panic_reason(payload: Box<dyn Any + Send>) -> String {
    payload
        .downcast_ref::<&str>()
        .map(|s| s.to_string())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "unknown panic".to_string())
}

impl Drop for SiteGroupStream {
    fn drop(&mut self) {
        // Closing the channel makes a blocked or later send fail, which ends the reader.
        self.rx.take();
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

/// Starts reading `set` in the background. `region` is a 1-based inclusive
/// `(start, end)`; sites outside it are skipped and reading stops after `end`.
pub fn spawn(set: &CompanionSet, region: Option<(u32, u32)>) -> Result<SiteGroupStream> {
    spawn_with(set, region, MAX_PREFETCH_BYTES)
}

/// [`spawn`] with the largest row group to prefetch, in bytes.
fn spawn_with(
    set: &CompanionSet,
    region: Option<(u32, u32)>,
    max_prefetch: usize,
) -> Result<SiteGroupStream> {
    let files = set.files.clone();
    let (start, end) = region.unwrap_or((0, u32::MAX));
    spawn_thread(move |tx| run(&files, start, end, max_prefetch, tx))
}

fn spawn_thread<F>(body: F) -> Result<SiteGroupStream>
where
    F: FnOnce(Sender<Result<SiteGroup>>) + Send + 'static,
{
    let (tx, rx) = crossbeam_channel::bounded(GROUP_CHANNEL_CAPACITY);
    let handle = std::thread::Builder::new()
        .name("varoco-qc-reader".to_string())
        .spawn(move || body(tx))
        .context("failed to spawn companion reader thread")?;
    Ok(SiteGroupStream {
        rx: Some(rx),
        handle: Some(handle),
        done: false,
    })
}

/// Whether reading should go on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Flow {
    Continue,
    Stop,
}

/// Where the reader thread spent its time, logged when it ends.
#[derive(Default)]
struct ReaderTimes {
    /// Opening files, reading their footers and planning the row groups to read
    open: Duration,
    /// Waiting for the prefetch thread to deliver the next row group
    fetch_wait: Duration,
    /// Decoding batches from the prefetched row groups
    decode: Duration,
    /// Turning rows into site groups, including `send_wait`
    group: Duration,
    /// Blocked sending a site group because the channel was full
    send_wait: Duration,
    row_groups: usize,
}

/// Accumulates rows into the current site and sends finished sites downstream.
struct Sink {
    tx: Sender<Result<SiteGroup>>,
    current: Option<SiteGroup>,
    times: ReaderTimes,
}

impl Sink {
    /// Sends the current site, if any. `Stop` when the consumer is gone.
    fn flush(&mut self) -> Flow {
        match self.current.take() {
            Some(group) => {
                let started = Instant::now();
                let sent = self.tx.send(Ok(group));
                self.times.send_wait += started.elapsed();
                match sent {
                    Ok(()) => Flow::Continue,
                    Err(_) => Flow::Stop,
                }
            }
            None => Flow::Continue,
        }
    }
}

fn run(
    files: &[CompanionFile],
    start: u32,
    end: u32,
    max_prefetch: usize,
    tx: Sender<Result<SiteGroup>>,
) {
    let mut sink = Sink {
        tx,
        current: None,
        times: ReaderTimes::default(),
    };
    let outcome = (|| -> Result<()> {
        let planning = Instant::now();
        let plan = plan_reads(files, start, end, max_prefetch)?;
        sink.times.open += planning.elapsed();
        sink.times.row_groups = plan.reads.len();
        if plan.reads.is_empty() {
            return Ok(());
        }
        let mut prefetch = Prefetch::spawn(&plan)?;
        for read in &plan.reads {
            let file = &plan.files[read.file];
            let source = if plan.prefetched(read) {
                Source::Prefetched(&mut prefetch)
            } else {
                Source::File
            };
            let flow = decode_row_group(file, *read, source, start, end, &mut sink)
                .with_context(|| format!("{}", file.path.display()))?;
            if flow == Flow::Stop {
                break;
            }
        }
        // Joins the prefetch thread, so its log line comes before the reader's.
        prefetch.finish();
        Ok(())
    })();
    match outcome {
        Ok(()) => {
            sink.flush();
        }
        // A half-built site is dropped: the error is what the consumer needs to see.
        Err(err) => {
            let _ = sink.tx.send(Err(err));
        }
    }
    // Logged before the channel closes, so it precedes the end of the stream.
    let t = &sink.times;
    log::info!(
        "Companion reader: {:.3}s opening files, {:.3}s waiting for prefetched row groups, \
         {:.3}s decoding {} row group(s), {:.3}s building site groups (of which {:.3}s waiting \
         for the main thread)",
        t.open.as_secs_f64(),
        t.fetch_wait.as_secs_f64(),
        t.decode.as_secs_f64(),
        t.row_groups,
        t.group.as_secs_f64(),
        t.send_wait.as_secs_f64()
    );
}

/// A companion file with row groups to read: its footer, already parsed, and the columns read.
struct PlannedFile {
    path: PathBuf,
    meta: ArrowReaderMetadata,
    mask: ProjectionMask,
    len: u64,
}

/// The row groups to read, in reading order, and the files they are in.
struct ReadPlan {
    files: Vec<PlannedFile>,
    reads: Vec<RowGroupRead>,
    /// Row groups longer than this many bytes are not prefetched but decoded from the file.
    max_prefetch: usize,
}

impl ReadPlan {
    fn prefetched(&self, read: &RowGroupRead) -> bool {
        read.len <= self.max_prefetch
    }
}

/// Plans the row groups of `files` that may hold positions in `start..=end`: whole files are
/// skipped by their first and last positions, row groups by their `pos` statistics, and
/// planning stops at the first row group that starts after `end`.
fn plan_reads(
    files: &[CompanionFile],
    start: u32,
    end: u32,
    max_prefetch: usize,
) -> Result<ReadPlan> {
    let mut plan = ReadPlan {
        files: Vec::new(),
        reads: Vec::new(),
        max_prefetch,
    };
    for file in files {
        if file.first_pos.is_some_and(|first| first > end) {
            break;
        }
        if file.last_pos.is_some_and(|last| last < start) {
            continue;
        }
        let (planned, row_groups, reaches_end) = plan_file(&file.path, start, end)
            .with_context(|| format!("{}", file.path.display()))?;
        if !row_groups.is_empty() {
            let index = plan.files.len();
            for (row_group, (offset, len)) in row_groups {
                plan.reads.push(RowGroupRead {
                    file: index,
                    row_group,
                    start: offset,
                    len,
                });
            }
            plan.files.push(planned);
        }
        if reaches_end {
            break;
        }
    }
    Ok(plan)
}

/// Reads the footer of `path` and selects its row groups for `start..=end`. Returns the file,
/// each selected row group with its byte range, and whether reading can stop after this file.
#[allow(clippy::type_complexity)]
fn plan_file(
    path: &std::path::Path,
    start: u32,
    end: u32,
) -> Result<(PlannedFile, Vec<(usize, (u64, usize))>, bool)> {
    let file = File::open(path).context("failed to open file")?;
    let len = file.metadata().context("failed to stat file")?.len();
    let meta = ArrowReaderMetadata::load(
        &file,
        ArrowReaderOptions::new().with_skip_arrow_metadata(true),
    )
    .context("not a readable Parquet file")?;

    let descr = meta.parquet_schema();
    let leaf = |name: &str| {
        descr
            .columns()
            .iter()
            .position(|c| c.path().parts().len() == 1 && c.name() == name)
            .with_context(|| format!("missing column `{name}`"))
    };
    let pos_col = leaf("pos")?;
    let leaves = READ_COLUMNS
        .iter()
        .map(|name| leaf(name))
        .collect::<Result<Vec<_>>>()?;
    let mask = ProjectionMask::leaves(descr, leaves.iter().copied());

    let (row_groups, reaches_end) = select_row_groups(meta.metadata(), pos_col, start, end);
    let mut spans = Vec::with_capacity(row_groups.len());
    for rg in row_groups {
        let (offset, span_len) = row_group_span(meta.metadata().row_group(rg), &leaves);
        // The footer's sizes are not checked by the Parquet reader; a range past the end would
        // be allocated before the read fails.
        if offset.saturating_add(span_len as u64) > len {
            bail!(
                "row group {rg}: its column data ({span_len} bytes at offset {offset}) runs past \
                 the end of the file ({len} bytes)"
            );
        }
        spans.push((rg, (offset, span_len)));
    }
    let planned = PlannedFile {
        path: path.to_path_buf(),
        meta,
        mask,
        len,
    };
    Ok((planned, spans, reaches_end))
}

/// Where a row group's bytes come from.
enum Source<'a> {
    /// The next row group the prefetch thread delivers.
    Prefetched(&'a mut Prefetch),
    /// The file itself, page by page (row groups over the prefetch limit).
    File,
}

/// Decodes one row group into `sink`.
fn decode_row_group(
    file: &PlannedFile,
    read: RowGroupRead,
    source: Source,
    start: u32,
    end: u32,
    sink: &mut Sink,
) -> Result<Flow> {
    match source {
        Source::Prefetched(prefetch) => {
            let waiting = Instant::now();
            let bytes = prefetch.next()?;
            sink.times.fetch_wait += waiting.elapsed();
            let held = bytes.clone();
            let input = RangeChunk::new(read.start, bytes, file.len);
            let flow = decode_batches(input, file, read, start, end, sink);
            // The reader and its chunk are gone, so the buffer is ours again.
            prefetch.recycle(held);
            flow
        }
        Source::File => {
            let opening = Instant::now();
            let input = File::open(&file.path).context("failed to open file")?;
            sink.times.open += opening.elapsed();
            decode_batches(input, file, read, start, end, sink)
        }
    }
}

fn decode_batches<R: ChunkReader + 'static>(
    input: R,
    file: &PlannedFile,
    read: RowGroupRead,
    start: u32,
    end: u32,
    sink: &mut Sink,
) -> Result<Flow> {
    let decoding = Instant::now();
    let mut batches = ParquetRecordBatchReaderBuilder::new_with_metadata(input, file.meta.clone())
        .with_projection(file.mask.clone())
        .with_row_groups(vec![read.row_group])
        .with_batch_size(BATCH_ROWS)
        .build()
        .context("failed to start reading")?;
    sink.times.decode += decoding.elapsed();
    loop {
        let decoding = Instant::now();
        let next = batches.next();
        sink.times.decode += decoding.elapsed();
        let Some(batch) = next else { break };
        let batch = batch.context("failed to read row group")?;
        let grouping = Instant::now();
        let flow = process_batch(&batch, start, end, sink)?;
        sink.times.group += grouping.elapsed();
        if flow == Flow::Stop {
            return Ok(Flow::Stop);
        }
    }
    Ok(Flow::Continue)
}

/// The prefetch thread: reads the planned row groups in order, each with one read, and hands
/// them over through a channel of [`PREFETCH_ROW_GROUPS`]; decoded row groups' buffers go back
/// to it for reuse. Dropping it stops and joins it.
struct Prefetch {
    rx: Option<Receiver<Result<Bytes>>>,
    recycle_tx: Sender<Vec<u8>>,
    handle: Option<JoinHandle<()>>,
}

impl Prefetch {
    /// Starts reading the row groups of `plan` that are within the prefetch limit.
    fn spawn(plan: &ReadPlan) -> Result<Self> {
        let paths: Vec<PathBuf> = plan.files.iter().map(|f| f.path.clone()).collect();
        let reads: Vec<RowGroupRead> = plan
            .reads
            .iter()
            .filter(|r| plan.prefetched(r))
            .copied()
            .collect();
        let (tx, rx) = crossbeam_channel::bounded(PREFETCH_ROW_GROUPS);
        // Never more buffers in circulation than row groups held at once.
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded(PREFETCH_ROW_GROUPS + 2);
        let handle = std::thread::Builder::new()
            .name("varoco-qc-fetch".to_string())
            .spawn(move || prefetch(&paths, &reads, tx, recycle_rx))
            .context("failed to spawn companion prefetch thread")?;
        Ok(Self {
            rx: Some(rx),
            recycle_tx,
            handle: Some(handle),
        })
    }

    /// Hands a decoded row group's buffer back for the next read (dropped if it cannot be).
    fn recycle(&self, bytes: Bytes) {
        if let Some(buf) = reclaim(bytes) {
            let _ = self.recycle_tx.try_send(buf);
        }
    }

    /// The next row group's bytes, in plan order.
    fn next(&mut self) -> Result<Bytes> {
        let rx = self.rx.as_ref().context("companion prefetch already finished")?;
        match rx.recv() {
            Ok(item) => item,
            // The thread ends early only after sending an error, so this is a panic.
            Err(_) => {
                let reason = match self.handle.take().map(JoinHandle::join) {
                    Some(Err(payload)) => panic_reason(payload),
                    _ => "it stopped before delivering every row group".to_string(),
                };
                bail!("companion prefetch thread failed: {reason}")
            }
        }
    }

    /// Stops the thread (a blocked send fails once the channel closes) and waits for it.
    fn finish(&mut self) {
        self.rx.take();
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

impl Drop for Prefetch {
    fn drop(&mut self) {
        self.finish();
    }
}

fn prefetch(
    paths: &[PathBuf],
    reads: &[RowGroupRead],
    tx: Sender<Result<Bytes>>,
    recycled: Receiver<Vec<u8>>,
) {
    let mut reading = Duration::ZERO;
    let (mut bytes_read, mut sent, mut largest, mut reused) = (0u64, 0usize, 0usize, 0usize);
    let mut open: Option<(usize, File)> = None;
    for read in reads {
        let started = Instant::now();
        let path = &paths[read.file];
        let result = (|| -> Result<Bytes> {
            if open.as_ref().is_none_or(|(i, _)| *i != read.file) {
                let file = File::open(path)
                    .with_context(|| format!("failed to open {}", path.display()))?;
                open = Some((read.file, file));
            }
            let (_, file) = open.as_ref().expect("opened above");
            let buf = match recycled.try_recv() {
                Ok(buf) => {
                    reused += 1;
                    buf
                }
                Err(_) => Vec::new(),
            };
            read_range(file, path, read.start, read.len, buf)
        })();
        reading += started.elapsed();
        let failed = result.is_err();
        if let Ok(bytes) = &result {
            bytes_read += bytes.len() as u64;
            largest = largest.max(bytes.len());
        }
        if tx.send(result).is_err() || failed {
            break;
        }
        sent += 1;
    }
    log::info!(
        "Companion prefetch: {:.3}s reading {bytes_read} bytes in {sent} row group(s) \
         (largest {largest} bytes, {reused} into a reused buffer)",
        reading.as_secs_f64()
    );
}

/// Row groups that may hold positions in `start..=end`, using `pos` statistics where
/// present (a group without them is always kept). The flag is true when a row group
/// starts after `end`, i.e. nothing further in this or later files is needed.
fn select_row_groups(
    meta: &ParquetMetaData,
    pos_col: usize,
    start: u32,
    end: u32,
) -> (Vec<usize>, bool) {
    let mut selected = Vec::new();
    for rg in 0..meta.num_row_groups() {
        let group = meta.row_group(rg);
        if group.num_rows() == 0 {
            continue;
        }
        if let Some(Statistics::Int32(stats)) = group.column(pos_col).statistics() {
            if stats.max_opt().is_some_and(|&max| (max as u32) < start) {
                continue;
            }
            if stats.min_opt().is_some_and(|&min| (min as u32) > end) {
                return (selected, true);
            }
        }
        selected.push(rg);
    }
    (selected, false)
}

fn column<'a, T: 'static>(batch: &'a RecordBatch, name: &str) -> Result<&'a T> {
    let array = batch
        .column_by_name(name)
        .with_context(|| format!("missing column `{name}`"))?;
    if array.null_count() > 0 {
        bail!("column `{name}` contains nulls");
    }
    array
        .as_any()
        .downcast_ref::<T>()
        .with_context(|| format!("column `{name}` has an unexpected type"))
}

fn process_batch(batch: &RecordBatch, start: u32, end: u32, sink: &mut Sink) -> Result<Flow> {
    let pos = column::<UInt32Array>(batch, "pos")?;
    let ref_allele = column::<StringArray>(batch, "ref")?;
    let alt = column::<StringArray>(batch, "alt")?;
    let sample_idx = column::<UInt32Array>(batch, "sample_idx")?;
    let gt_before = column::<StringArray>(batch, "gt_before")?;
    let fail_dp = column::<BooleanArray>(batch, "fail_dp")?;
    let fail_gq = column::<BooleanArray>(batch, "fail_gq")?;

    for i in 0..batch.num_rows() {
        let p = pos.value(i);
        if p < start {
            continue;
        }
        if p > end {
            sink.flush();
            return Ok(Flow::Stop);
        }

        let (r, a) = (ref_allele.value(i), alt.value(i));
        let same_site = sink
            .current
            .as_ref()
            .is_some_and(|g| g.pos == p && g.ref_allele == r && g.alt == a);
        if !same_site {
            if sink.flush() == Flow::Stop {
                return Ok(Flow::Stop);
            }
            sink.current = Some(SiteGroup {
                pos: p,
                ref_allele: r.to_string(),
                alt: a.to_string(),
                cells: Vec::new(),
            });
        }

        let gt = parse_gt_before(gt_before.value(i)).with_context(|| format!("at pos {p}"))?;
        if let Some(group) = sink.current.as_mut() {
            group.cells.push(MaskedCell {
                sample_idx: sample_idx.value(i),
                gt_before: gt,
                fail_dp: fail_dp.value(i),
                fail_gq: fail_gq.value(i),
            });
        }
    }
    Ok(Flow::Continue)
}

#[cfg(test)]
mod tests {
    use super::super::test_support::{write_companion, write_companion_no_stats, TestRow};
    use super::super::{open_companions, VarocoQc};
    use super::*;
    use std::path::{Path, PathBuf};

    const V: VarocoQc = VarocoQc {
        min_dp: 10,
        min_gq: 20,
    };

    fn row(pos: u32, ref_allele: &'static str, alt: &'static str, sample_idx: u32) -> TestRow {
        TestRow {
            chrom: "chr22",
            pos,
            ref_allele,
            alt,
            sample_idx,
            gt_before: "0/1",
            fail_dp: sample_idx.is_multiple_of(2),
            fail_gq: sample_idx.is_multiple_of(3),
        }
    }

    fn write(dir: &Path, name: &str, rows: &[TestRow], rows_per_group: usize) -> PathBuf {
        let path = dir.join(name);
        write_companion(&path, rows, 10, 20, rows_per_group);
        path
    }

    fn collect(stream: SiteGroupStream) -> Vec<SiteGroup> {
        stream.map(|g| g.unwrap()).collect()
    }

    fn keys(groups: &[SiteGroup]) -> Vec<(u32, &str, &str)> {
        groups
            .iter()
            .map(|g| (g.pos, g.ref_allele.as_str(), g.alt.as_str()))
            .collect()
    }

    #[test]
    fn parse_gt_before_cases() {
        assert_eq!(parse_gt_before("0/0").unwrap(), (0, 0));
        assert_eq!(parse_gt_before("./1").unwrap(), (-1, 1));
        assert_eq!(parse_gt_before("1/.").unwrap(), (1, -1));
        assert_eq!(parse_gt_before("1|2").unwrap(), (1, 2));
        assert_eq!(parse_gt_before("0/12").unwrap(), (0, 12));
        // varoco only masks called genotypes, so a gt_before with no called allele is invalid.
        assert!(parse_gt_before("./.").is_err());
        assert!(parse_gt_before(".|.").is_err());
        assert_eq!(parse_gt_before("127/0").unwrap(), (127, 0));
        assert!(parse_gt_before("0/200").is_err());
        assert!(parse_gt_before("0/128").is_err());
        assert!(parse_gt_before("abc").is_err());
        assert!(parse_gt_before("0/1/2").is_err());
        assert!(parse_gt_before("").is_err());
        assert!(parse_gt_before("0/").is_err());
        assert!(parse_gt_before("/1").is_err());
        assert!(parse_gt_before("-1/0").is_err());
        assert!(parse_gt_before("+1/0").is_err());
        assert!(parse_gt_before("0 /1").is_err());
    }

    #[test]
    fn groups_span_row_groups_and_files() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "a.qc.parquet",
            &[
                row(100, "A", "G", 1),
                row(100, "A", "G", 2),
                row(100, "A", "G", 3),
                row(100, "A", "G", 4),
            ],
            2,
        );
        let b = write(
            dir.path(),
            "b.qc.parquet",
            &[row(100, "A", "G", 5), row(200, "C", "T", 1)],
            2,
        );
        let set = open_companions(&[a, b], V).unwrap();
        let groups = collect(spawn(&set, None).unwrap());
        assert_eq!(keys(&groups), vec![(100, "A", "G"), (200, "C", "T")]);
        let first = &groups[0];
        assert_eq!(
            first.cells.iter().map(|c| c.sample_idx).collect::<Vec<_>>(),
            vec![1, 2, 3, 4, 5]
        );
        assert_eq!(first.cells[1].gt_before, (0, 1));
        assert!(first.cells[1].fail_dp && !first.cells[1].fail_gq);
        assert!(!first.cells[2].fail_dp && first.cells[2].fail_gq);
        assert_eq!(groups[1].cells.len(), 1);
    }

    #[test]
    fn sites_with_same_pos_different_alleles_are_separate_groups() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(
            dir.path(),
            "a.qc.parquet",
            &[
                row(100, "A", "G", 1),
                row(100, "A", "G", 2),
                row(100, "A", "AT", 1),
                row(100, "A", "AT", 3),
            ],
            3,
        );
        let set = open_companions(&[a], V).unwrap();
        let groups = collect(spawn(&set, None).unwrap());
        assert_eq!(keys(&groups), vec![(100, "A", "G"), (100, "A", "AT")]);
        assert_eq!(groups[0].cells.len(), 2);
        assert_eq!(groups[1].cells.len(), 2);
    }

    #[test]
    fn region_skips_and_stops() {
        let dir = tempfile::tempdir().unwrap();
        let rows = [
            row(50, "A", "G", 1),
            row(50, "A", "G", 2),
            row(100, "A", "G", 1),
            row(100, "A", "G", 2),
            row(150, "A", "G", 1),
            row(200, "A", "G", 1),
            row(200, "A", "G", 2),
        ];
        // With statistics the first row groups are skipped; without them rows are
        // decoded and dropped. Both must agree.
        let with_stats = write(dir.path(), "stats.qc.parquet", &rows, 2);
        let no_stats = dir.path().join("nostats.qc.parquet");
        write_companion_no_stats(&no_stats, &rows, 2);
        for path in [with_stats, no_stats] {
            let set = open_companions(&[path], V).unwrap();
            let groups = collect(spawn(&set, Some((100, 150))).unwrap());
            assert_eq!(keys(&groups), vec![(100, "A", "G"), (150, "A", "G")]);
            assert_eq!(groups[0].cells.len(), 2);
            assert_eq!(groups[1].cells.len(), 1);
        }
    }

    #[test]
    fn region_skips_whole_files() {
        let dir = tempfile::tempdir().unwrap();
        let a = write(dir.path(), "a.qc.parquet", &[row(10, "A", "G", 1)], 2);
        let b = write(dir.path(), "b.qc.parquet", &[row(500, "A", "G", 1)], 2);
        let c = write(dir.path(), "c.qc.parquet", &[row(900, "A", "G", 1)], 2);
        let set = open_companions(&[a, b, c], V).unwrap();
        let groups = collect(spawn(&set, Some((400, 600))).unwrap());
        assert_eq!(keys(&groups), vec![(500, "A", "G")]);
    }

    #[test]
    fn bad_gt_before_surfaces_as_error() {
        let dir = tempfile::tempdir().unwrap();
        let mut bad = row(150, "A", "G", 2);
        bad.gt_before = "x";
        let path = write(
            dir.path(),
            "bad.qc.parquet",
            &[row(100, "A", "G", 1), bad],
            4,
        );
        let set = open_companions(&[path], V).unwrap();
        let mut stream = spawn(&set, None).unwrap();
        // The complete site before the bad row is still delivered.
        assert_eq!(stream.next().unwrap().unwrap().pos, 100);
        let err = stream.next().expect("an item").unwrap_err();
        let text = format!("{err:#}");
        assert!(text.contains("bad.qc.parquet"), "{text}");
        assert!(text.contains("150"), "{text}");
        assert!(stream.next().is_none());
    }

    #[test]
    fn empty_set_yields_nothing() {
        let set = open_companions(&[], V).unwrap();
        assert!(collect(spawn(&set, None).unwrap()).is_empty());

        let dir = tempfile::tempdir().unwrap();
        let empty = write(dir.path(), "empty.qc.parquet", &[], 2);
        let set = open_companions(&[empty], V).unwrap();
        assert!(collect(spawn(&set, None).unwrap()).is_empty());
    }

    #[test]
    fn dropping_the_stream_early_stops_the_reader() {
        let dir = tempfile::tempdir().unwrap();
        // Many more groups than the channel holds, so the reader blocks on send.
        let rows: Vec<TestRow> = (1..=(GROUP_CHANNEL_CAPACITY as u32 * 4))
            .map(|p| row(p, "A", "G", 1))
            .collect();
        let path = write(dir.path(), "many.qc.parquet", &rows, 16);
        let set = open_companions(&[path], V).unwrap();
        let mut stream = spawn(&set, None).unwrap();
        assert_eq!(stream.next().unwrap().unwrap().pos, 1);
        drop(stream); // joins the reader thread; a hang here fails the test by timeout
    }

    #[test]
    fn dropping_the_stream_early_stops_reader_and_prefetch() {
        let dir = tempfile::tempdir().unwrap();
        // Many small row groups and many more sites than the channel holds, so the reader is
        // blocked sending sites and the prefetch thread blocked sending row groups.
        let rows: Vec<TestRow> = (1..=(GROUP_CHANNEL_CAPACITY as u32 * 8))
            .map(|p| row(p, "A", "G", 1))
            .collect();
        let path = write(dir.path(), "many.qc.parquet", &rows, 4);
        let set = open_companions(&[path], V).unwrap();
        let mut stream = spawn(&set, None).unwrap();
        assert_eq!(stream.next().unwrap().unwrap().pos, 1);
        drop(stream); // must return: the reader joins the prefetch thread
    }

    /// Groups built from `rows` directly: consecutive rows with the same site form one group.
    fn expected_groups(rows: &[TestRow]) -> Vec<SiteGroup> {
        let mut out: Vec<SiteGroup> = Vec::new();
        for r in rows {
            let cell = MaskedCell {
                sample_idx: r.sample_idx,
                gt_before: parse_gt_before(r.gt_before).unwrap(),
                fail_dp: r.fail_dp,
                fail_gq: r.fail_gq,
            };
            match out.last_mut() {
                Some(g) if g.pos == r.pos && g.ref_allele == r.ref_allele && g.alt == r.alt => {
                    g.cells.push(cell)
                }
                _ => out.push(SiteGroup {
                    pos: r.pos,
                    ref_allele: r.ref_allele.to_string(),
                    alt: r.alt.to_string(),
                    cells: vec![cell],
                }),
            }
        }
        out
    }

    #[test]
    fn groups_match_across_many_row_groups_and_files() {
        let dir = tempfile::tempdir().unwrap();
        const GTS: [&str; 3] = ["0/1", "1/1", "./1"];
        // 4 cells per site and 10 rows per file, so sites cross row-group and file boundaries.
        let rows: Vec<TestRow> = (0..30u32)
            .map(|i| TestRow {
                gt_before: GTS[i as usize % 3],
                ..row(100 + i / 4, "A", if i % 8 < 4 { "G" } else { "T" }, i % 4)
            })
            .collect();
        let paths: Vec<PathBuf> = [(0, 1), (1, 3), (2, 7)]
            .iter()
            .map(|&(k, per_group)| {
                write(
                    dir.path(),
                    &format!("s{k}.qc.parquet"),
                    &rows[k * 10..k * 10 + 10],
                    per_group,
                )
            })
            .collect();
        let set = open_companions(&paths, V).unwrap();
        assert_eq!(collect(spawn(&set, None).unwrap()), expected_groups(&rows));
        // A region inside the second file: only its sites, complete.
        let inside: Vec<TestRow> = rows.iter().filter(|r| (103..=105).contains(&r.pos)).copied().collect();
        assert_eq!(collect(spawn(&set, Some((103, 105))).unwrap()), expected_groups(&inside));
    }

    /// A planned range the file cannot supply (it shrank after the footer was read) is an
    /// error naming the file, not an early end of the stream.
    #[test]
    fn prefetch_read_error_names_the_file() {
        let dir = tempfile::tempdir().unwrap();
        let rows: Vec<TestRow> = (1..=20).map(|p| row(p, "A", "G", 1)).collect();
        let path = write(dir.path(), "short.qc.parquet", &rows, 5);
        let set = open_companions(std::slice::from_ref(&path), V).unwrap();
        let mut plan = plan_reads(&set.files, 0, u32::MAX, MAX_PREFETCH_BYTES).unwrap();
        assert_eq!(plan.reads.len(), 4);
        plan.reads[1].len += 1 << 20;
        let mut prefetch = Prefetch::spawn(&plan).unwrap();
        prefetch.next().unwrap();
        let err = format!("{:#}", prefetch.next().unwrap_err());
        assert!(err.contains("short.qc.parquet"), "{err}");
        assert!(err.contains("failed to read"), "{err}");
    }

    /// A footer whose column chunks run past the end of the file (here: data bytes cut out
    /// before an intact footer) is an error at planning, before anything is allocated for it.
    #[test]
    fn row_group_past_the_end_of_the_file_is_error() {
        let dir = tempfile::tempdir().unwrap();
        // Enough varied data that the column chunks are larger than the footer.
        let rows: Vec<TestRow> = (1..=20_000u32)
            .map(|p| row(p, "A", "G", p.wrapping_mul(7919) % 100_000))
            .collect();
        let path = write(dir.path(), "cut.qc.parquet", &rows, 5_000);
        let bytes = std::fs::read(&path).unwrap();
        let n = bytes.len();
        let footer_len = u32::from_le_bytes(bytes[n - 8..n - 4].try_into().unwrap()) as usize;
        let footer_start = n - 8 - footer_len;
        // Where the column data ends (page indexes may follow it before the footer).
        let meta = ArrowReaderMetadata::load(&File::open(&path).unwrap(), Default::default()).unwrap();
        let data_end = meta
            .metadata()
            .row_groups()
            .iter()
            .flat_map(|rg| rg.columns().iter().map(|c| c.byte_range().0 + c.byte_range().1))
            .max()
            .unwrap() as usize;
        // Keep the data up to 64 + footer_len + 8 bytes before its end, then the footer: the
        // last chunks then claim bytes past the end of the shorter file.
        let keep = data_end - (64 + footer_len + 8);
        assert!(keep > 4, "fixture too small");
        let mut shorter = bytes[..keep].to_vec();
        shorter.extend_from_slice(&bytes[footer_start..]);
        assert!((shorter.len() as usize) < data_end);
        std::fs::write(&path, shorter).unwrap();
        let err = format!("{:#}", plan_file(&path, 0, u32::MAX).err().expect("an error"));
        assert!(err.contains("past the end of the file"), "{err}");
    }

    /// Row groups larger than the prefetch limit are decoded straight from the file, with the
    /// same result.
    #[test]
    fn row_groups_over_the_prefetch_limit_are_read_from_the_file() {
        let dir = tempfile::tempdir().unwrap();
        let rows: Vec<TestRow> = (0..30u32).map(|i| row(100 + i / 4, "A", "G", i % 4)).collect();
        let a = write(dir.path(), "a.qc.parquet", &rows[..13], 3);
        let b = write(dir.path(), "b.qc.parquet", &rows[13..], 5);
        let set = open_companions(&[a, b], V).unwrap();
        for limit in [0, 1 << 30] {
            let groups = collect(spawn_with(&set, None, limit).unwrap());
            assert_eq!(groups, expected_groups(&rows), "prefetch limit {limit}");
        }
    }

    #[test]
    fn reader_panic_surfaces_as_error() {
        let mut stream = spawn_thread(|_tx| panic!("boom")).unwrap();
        let err = stream.next().expect("an item").unwrap_err();
        assert!(format!("{err:#}").contains("boom"), "{err:#}");
        assert!(stream.next().is_none());
    }
}
