//! TheFlashVcfReaderParallel - Pipelined VCF reader with background I/O.
//!
//! This reader overlaps I/O + decompression with parsing by running the
//! BGZF reader in a background thread. Lines are passed through a bounded
//! channel to the main thread for parsing; the main thread sends each line's buffer back
//! for reuse, so a line is copied once (from the decompressed block into its buffer).
//!
//! With `set_parse_threads(n)` for n > 1, n parse threads parse the lines instead: the BGZF
//! thread deals line k to thread k % n, and `next_variant` takes the records from the threads
//! in the same turn, so they come back in file order.
//!
//! Performance benefit: Hides I/O latency and decompression time behind parsing.

use anyhow::{bail, Context, Result};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver, Sender, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use crate::variant_reader::{UnifiedVariant, VariantReader};

use super::bgzf::{BgzfReader, BgzfTiming};
use super::header::VcfHeader;
use super::record_parser::RecordParser;
use super::tabix_resolver::TabixResolver;

/// Channel buffer size (number of lines to buffer)
/// With ~2.3MB per VCF line (150k samples), 8 lines = ~18MB buffer
const CHANNEL_BUFFER_SIZE: usize = 64;

/// Lines (or records) each parse thread's input (and output) channel holds, with several
/// parse threads
const PARSE_CHANNEL_SIZE: usize = 4;

/// A line buffer back from the parser is reused only up to this many times the mean line length
/// so far, and always up to `MIN_KEPT_CAPACITY`.
const KEPT_CAPACITY_PER_MEAN_LINE: usize = 4;

/// See `KEPT_CAPACITY_PER_MEAN_LINE`.
const MIN_KEPT_CAPACITY: usize = 4 << 20;

/// The BGZF thread's line buffers: those the parser has finished with, for reuse, so a line is
/// copied once. A buffer keeps the capacity of the longest line it held, and a site with many
/// alleles can be dozens of times longer than a typical line (in a large cohort, a few MB on average and
/// tens of MB at the longest), so reusing every buffer made all of them that large over a run (3.6 GB for the 66
/// buffers of one job). One that grew past `limit()` is dropped instead.
struct LineBuffers {
    recycled: Receiver<Vec<u8>>,
    lines: u64,
    bytes: u64,
    released: u64,
}

impl LineBuffers {
    fn new(recycled: Receiver<Vec<u8>>) -> Self {
        Self { recycled, lines: 0, bytes: 0, released: 0 }
    }

    /// A buffer for the next line: one back from the parser if there is one and it is not larger
    /// than `limit()`, else a new one.
    fn take(&mut self) -> Vec<u8> {
        match self.recycled.try_recv() {
            Ok(buffer) if buffer.capacity() <= self.limit() => buffer,
            Ok(_) => {
                self.released += 1;
                Vec::new()
            }
            Err(_) => Vec::new(),
        }
    }

    /// Count a line of `len` bytes.
    fn note_line(&mut self, len: usize) {
        self.lines += 1;
        self.bytes += len as u64;
    }

    /// The largest capacity a buffer may have to be reused.
    fn limit(&self) -> usize {
        let mean = if self.lines == 0 { 0 } else { (self.bytes / self.lines) as usize };
        (mean * KEPT_CAPACITY_PER_MEAN_LINE).max(MIN_KEPT_CAPACITY)
    }

    /// How many buffers were dropped for being larger than `limit()`.
    fn released(&self) -> u64 {
        self.released
    }
}

/// Message type for the line channel
enum LineMessage {
    /// A complete VCF line (owned)
    Line(Vec<u8>),
    /// The end of the lines: end of file or a read error
    End(StreamEnd),
}

/// How the BGZF thread's lines end.
enum StreamEnd {
    /// End of file reached
    Eof,
    /// An error occurred
    Error(String),
}

/// What the BGZF thread returns when it ends (at end of file, on an error, or when the reader
/// stops it, e.g. at the end of a region).
struct ProducerStats {
    /// None when the file could not be opened
    bgzf: Option<BgzfTiming>,
    read_time: Duration,
    send_wait: Duration,
}

/// What a parse thread sends to the main thread, in the order of the lines it was dealt.
enum Parsed {
    /// The record of one line (or why it could not be parsed), the line's length and the time
    /// parsing it took
    Record {
        variant: Result<UnifiedVariant>,
        line_len: usize,
        parse_time: Duration,
    },
    /// The end of the lines, forwarded in its place in the file
    End(StreamEnd),
}

/// Where `next_variant` takes the records from once reading has started.
enum Source {
    /// One parse thread: lines from the BGZF thread, parsed by the thread calling `next_variant`
    Lines {
        lines: Receiver<LineMessage>,
        /// Returns parsed lines' buffers to the BGZF thread for reuse
        recycler: Sender<Vec<u8>>,
    },
    /// Several parse threads: their records, taken from each thread in turn
    Parsed {
        outputs: Vec<Receiver<Parsed>>,
        /// The thread whose turn is next
        next: usize,
        workers: Vec<JoinHandle<()>>,
    },
}

/// One step of the record stream.
enum Step {
    Record(Result<UnifiedVariant>, usize),
    End(StreamEnd),
    /// A parse thread's channel closed before the end of the lines
    Stopped,
}

/// Timing breakdown for parallel reader
#[derive(Debug, Clone, Default)]
pub struct ParallelReaderTiming {
    /// Time spent in BGZF decompression and line buffering (producer thread)
    pub producer_read_time: Duration,
    /// Time the producer spent waiting to send (backpressure from full channel)
    pub producer_send_wait: Duration,
    /// Time the consumer spent waiting for lines (starved)
    pub consumer_wait_time: Duration,
    /// Time spent copying lines (in producer thread)
    pub line_copy_time: Duration,
    /// Time spent parsing variants (in consumer/main thread; summed over the parse threads
    /// when there are several)
    pub parse_time: Duration,
    /// Number of variants processed
    pub variant_count: u64,
    /// Total bytes of lines processed
    pub bytes_processed: u64,
}

/// High-performance parallel VCF reader.
///
/// Uses a background thread for I/O and decompression, overlapping
/// with parsing in the main thread.
pub struct TheFlashVcfReaderParallel {
    /// Path to VCF file
    path: PathBuf,
    /// Parsed VCF header
    header: VcfHeader,
    /// Header lines (raw bytes) for passthrough
    header_lines: Vec<Vec<u8>>,
    /// Parses each data line, with the parsing settings (sample subset, RNC, pass-through)
    parser: RecordParser,
    /// Sample filter: indices of samples to include (None = all)
    sample_filter: Option<Vec<usize>>,
    /// Number of samples to output (after filtering)
    output_sample_count: usize,
    /// Detailed timing breakdown
    timing: ParallelReaderTiming,
    /// Number of threads that parse records (1 = the thread calling `next_variant`)
    parse_threads: usize,
    /// Where records come from (None until the first `next_variant`)
    source: Option<Source>,
    /// Handle to background reader thread (Option allows lazy initialization)
    reader_thread: Option<JoinHandle<ProducerStats>>,
    /// BGZF timing from the reader thread (populated after EOF)
    bgzf_timing: Option<BgzfTiming>,
    /// Whether we've reached EOF
    eof: bool,
    /// Region filter: (chrom, start, end) if set
    region: Option<(String, u64, u64)>,
    /// Whether we've passed the region (for early exit)
    past_region: bool,
    /// Tabix/CSI index for region queries
    tabix_resolver: Option<TabixResolver>,
    /// Virtual seek position (if set via region), shared with background thread
    seek_position: Arc<Mutex<Option<u64>>>,
    /// Whether reading has started (the background thread has been spawned); the parsing
    /// settings are fixed from then on
    thread_spawned: bool,
}

impl TheFlashVcfReaderParallel {
    /// Open a BGZF-compressed VCF file with parallel reading.
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref().to_path_buf();

        log::info!("Opening VCF with TheFlashVcfReaderParallel: {:?}", path);

        // Open BGZF reader for header parsing
        let mut bgzf = BgzfReader::new(&path)?;

        // Read and parse header
        let mut header_lines: Vec<Vec<u8>> = Vec::new();

        loop {
            let mut line = Vec::new();
            if !bgzf.read_line_into(&mut line)? {
                bail!("Unexpected EOF while reading VCF header");
            }
            if !line.starts_with(b"#") {
                bail!("Expected header line starting with #, got data");
            }
            let end_of_header = line.starts_with(b"#CHROM");
            header_lines.push(line);
            if end_of_header {
                break;
            }
        }

        // Parse header
        let header_refs: Vec<&[u8]> = header_lines.iter().map(|v| v.as_slice()).collect();
        let header = VcfHeader::parse(&header_refs)?;

        log::info!("TheFlashVcfReaderParallel: {} samples", header.sample_count);

        // Drop the initial reader - we'll create a new one in the thread
        // The thread will re-read and skip the header (small overhead)
        drop(bgzf);

        // Note: We don't spawn the background thread yet. It will be spawned lazily
        // when next_variant() is called. This allows set_region() to be called before
        // the thread starts, so we can pass the seek position to it.

        let parser = RecordParser::new(header.sample_count);

        Ok(Self {
            path,
            header,
            header_lines,
            parser,
            sample_filter: None,
            output_sample_count: 0,
            timing: ParallelReaderTiming::default(),
            parse_threads: 1,
            source: None,
            reader_thread: None,
            bgzf_timing: None,
            eof: false,
            region: None,
            past_region: false,
            tabix_resolver: None,
            seek_position: Arc::new(Mutex::new(None)),
            thread_spawned: false,
        })
    }

    /// Background thread function that reads lines and sends them on: line k (counting from 0)
    /// to `senders[k % senders.len()]`, and the end of the lines to the sender whose turn is next.
    /// Returns its timing when it ends.
    fn reader_thread_fn(
        path: PathBuf,
        senders: Vec<SyncSender<LineMessage>>,
        recycled: Receiver<Vec<u8>>,
        seek_position: Arc<Mutex<Option<u64>>>,
    ) -> ProducerStats {
        let mut producer_read_time = Duration::ZERO;
        let mut producer_send_wait = Duration::ZERO;
        let mut turn = 0usize;
        let end = |turn: usize, end: StreamEnd| {
            let _ = senders[turn].send(LineMessage::End(end));
        };

        // Open a fresh BGZF reader in this thread
        let bgzf_result = BgzfReader::new(&path);
        let mut bgzf = match bgzf_result {
            Ok(bgzf) => bgzf,
            Err(e) => {
                end(turn, StreamEnd::Error(format!("Failed to open BGZF: {}", e)));
                return ProducerStats {
                    bgzf: None,
                    read_time: producer_read_time,
                    send_wait: producer_send_wait,
                };
            }
        };

        // Check if we should seek to a specific position (for region queries)
        if let Ok(lock) = seek_position.lock() {
            if let Some(vpos) = *lock {
                // Seek to the region start position
                if let Err(e) = bgzf.seek_to_virtual_position(vpos) {
                    end(turn, StreamEnd::Error(format!("Failed to seek: {}", e)));
                    return ProducerStats {
                        bgzf: Some(bgzf.timing().clone()),
                        read_time: producer_read_time,
                        send_wait: producer_send_wait,
                    };
                }
                log::info!("TheFlashVcfReaderParallel: seeked to virtual position {}", vpos);
            }
        }

        let mut buffers = LineBuffers::new(recycled);
        loop {
            let mut line = buffers.take();
            let read_start = Instant::now();
            let line_result = bgzf.read_line_into(&mut line);
            producer_read_time += read_start.elapsed();
            buffers.note_line(line.len());

            match line_result {
                Ok(true) => {
                    // Skip header lines - the thread re-reads from the beginning
                    if line.starts_with(b"#") {
                        continue;
                    }
                    // Send line through channel (may block if channel is full)
                    let send_start = Instant::now();
                    if senders[turn].send(LineMessage::Line(line)).is_err() {
                        // Receiver dropped, stop reading
                        break;
                    }
                    producer_send_wait += send_start.elapsed();
                    turn = (turn + 1) % senders.len();
                }
                Ok(false) => {
                    end(turn, StreamEnd::Eof);
                    break;
                }
                Err(e) => {
                    end(turn, StreamEnd::Error(format!("Read error: {}", e)));
                    break;
                }
            }
        }
        log::info!(
            "TheFlashVcfReaderParallel: {} line buffer(s) larger than {:.1} MB not reused",
            buffers.released(),
            buffers.limit() as f64 / 1e6
        );
        ProducerStats {
            bgzf: Some(bgzf.timing().clone()),
            read_time: producer_read_time,
            send_wait: producer_send_wait,
        }
    }

    /// A parse thread: parses the lines it is dealt and sends their records on, in the order it
    /// got the lines. It ends after forwarding the end of the lines, or when its input closes.
    fn parse_thread_fn(
        mut parser: RecordParser,
        lines: Receiver<LineMessage>,
        records: SyncSender<Parsed>,
        recycler: Sender<Vec<u8>>,
    ) {
        while let Ok(msg) = lines.recv() {
            match msg {
                LineMessage::Line(line) => {
                    let parse_start = Instant::now();
                    let variant = parser.parse(&line);
                    let parse_time = parse_start.elapsed();
                    let line_len = line.len();
                    // The BGZF thread may have finished; then the buffer is just dropped
                    let _ = recycler.send(line);
                    let record = Parsed::Record {
                        variant,
                        line_len,
                        parse_time,
                    };
                    if records.send(record).is_err() {
                        return; // the reader was dropped
                    }
                }
                LineMessage::End(end) => {
                    let _ = records.send(Parsed::End(end));
                    return;
                }
            }
        }
    }

    /// Spawn the background reader thread and, with several parse threads, the parse threads
    /// (called lazily on first use)
    fn spawn_reader_thread(&mut self) -> Result<()> {
        if self.thread_spawned {
            return Ok(()); // Already spawned
        }

        let (recycler, recycled) = mpsc::channel::<Vec<u8>>();
        let (senders, source) = if self.parse_threads == 1 {
            let (sender, receiver) = mpsc::sync_channel::<LineMessage>(CHANNEL_BUFFER_SIZE);
            let source = Source::Lines {
                lines: receiver,
                recycler,
            };
            (vec![sender], source)
        } else {
            log::info!(
                "TheFlashVcfReaderParallel: parsing records on {} threads",
                self.parse_threads
            );
            let mut senders = Vec::with_capacity(self.parse_threads);
            let mut outputs = Vec::with_capacity(self.parse_threads);
            let mut workers = Vec::with_capacity(self.parse_threads);
            for i in 0..self.parse_threads {
                let (line_tx, line_rx) = mpsc::sync_channel::<LineMessage>(PARSE_CHANNEL_SIZE);
                let (record_tx, record_rx) = mpsc::sync_channel::<Parsed>(PARSE_CHANNEL_SIZE);
                let parser = self.parser.clone();
                let recycler = recycler.clone();
                let worker = thread::Builder::new()
                    .name(format!("flash-parse-{i}"))
                    .spawn(move || Self::parse_thread_fn(parser, line_rx, record_tx, recycler))
                    .context("failed to start a parse thread")?;
                senders.push(line_tx);
                outputs.push(record_rx);
                workers.push(worker);
            }
            let source = Source::Parsed {
                outputs,
                next: 0,
                workers,
            };
            (senders, source)
        };

        let path_clone = self.path.clone();
        let seek_position = Arc::clone(&self.seek_position);

        let reader_thread = thread::Builder::new()
            .name("flash-bgzf".to_string())
            .spawn(move || Self::reader_thread_fn(path_clone, senders, recycled, seek_position))
            .context("failed to start the VCF reader thread")?;

        self.source = Some(source);
        self.reader_thread = Some(reader_thread);
        self.thread_spawned = true;
        Ok(())
    }

    /// Parse records on `n` threads (1, the default, parses them on the thread calling
    /// `next_variant`). Records come back in file order for any `n`.
    pub fn set_parse_threads(&mut self, n: usize) -> Result<()> {
        self.check_not_started("the number of parse threads")?;
        if n == 0 {
            bail!("the number of parse threads must be at least 1");
        }
        self.parse_threads = n;
        Ok(())
    }

    /// Error when reading has started: the parse threads have their settings by then.
    fn check_not_started(&self, what: &str) -> Result<()> {
        if self.thread_spawned {
            bail!("{what} must be set before the first record is read");
        }
        Ok(())
    }

    /// Get the raw header lines
    pub fn header_lines(&self) -> &[Vec<u8>] {
        &self.header_lines
    }

    /// Get timing statistics
    pub fn timing(&self) -> &ParallelReaderTiming {
        &self.timing
    }

    /// Get BGZF timing (available after EOF)
    pub fn bgzf_timing(&self) -> Option<&BgzfTiming> {
        self.bgzf_timing.as_ref()
    }

    /// Print timing summary
    pub fn print_timing_summary(&self) {
        let total = self.timing.consumer_wait_time + self.timing.parse_time;
        if total.as_nanos() == 0 {
            return;
        }

        let mb_processed = self.timing.bytes_processed as f64 / (1024.0 * 1024.0);

        log::info!("TheFlashVcfReaderParallel Timing Breakdown:");
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!("  Parse threads: {}", self.parse_threads);
        log::info!("  Producer read time     {:>10.3}s  (I/O + decompress)",
            self.timing.producer_read_time.as_secs_f64());
        log::info!("  Producer send wait     {:>10.3}s  (backpressure)",
            self.timing.producer_send_wait.as_secs_f64());
        if self.parse_threads == 1 {
            let wait_pct = self.timing.consumer_wait_time.as_secs_f64() / total.as_secs_f64() * 100.0;
            let parse_pct = self.timing.parse_time.as_secs_f64() / total.as_secs_f64() * 100.0;
            log::info!("  Consumer wait time     {:>10.3}s  ({:>5.1}%)  (starved)",
                self.timing.consumer_wait_time.as_secs_f64(), wait_pct);
            log::info!("  Parse Variant          {:>10.3}s  ({:>5.1}%)",
                self.timing.parse_time.as_secs_f64(), parse_pct);
            log::info!("────────────────────────────────────────────────────────────────");
            log::info!("  Total (reader)         {:>10.3}s  [{} variants, {:.1} MB]",
                total.as_secs_f64(), self.timing.variant_count, mb_processed);
        } else {
            log::info!("  Consumer wait time     {:>10.3}s  (waiting for parsed records)",
                self.timing.consumer_wait_time.as_secs_f64());
            log::info!("  Parse Variant          {:>10.3}s  (summed over {} threads)",
                self.timing.parse_time.as_secs_f64(), self.parse_threads);
            log::info!("────────────────────────────────────────────────────────────────");
            log::info!("  Records                {} variants, {:.1} MB",
                self.timing.variant_count, mb_processed);
        }

        // Print BGZF timing if available
        if let Some(ref bgzf_timing) = self.bgzf_timing {
            bgzf_timing.print_summary();
        }
    }

    /// The next record in file order (parsed here or by a parse thread); None at end of file.
    fn next_record(&mut self) -> Result<Option<UnifiedVariant>> {
        let source = self.source.as_mut().context("Line receiver not available")?;
        let wait_start = Instant::now();
        let step = match source {
            Source::Lines { lines, recycler } => {
                let msg = lines.recv().context("Reader thread disconnected")?;
                self.timing.consumer_wait_time += wait_start.elapsed();
                match msg {
                    LineMessage::Line(line) => {
                        let parse_start = Instant::now();
                        let variant = self.parser.parse(&line);
                        self.timing.parse_time += parse_start.elapsed();
                        let line_len = line.len();
                        // The thread may have finished; then the buffer is just dropped
                        let _ = recycler.send(line);
                        Step::Record(variant, line_len)
                    }
                    LineMessage::End(end) => Step::End(end),
                }
            }
            Source::Parsed { outputs, next, .. } => {
                let msg = outputs[*next].recv();
                self.timing.consumer_wait_time += wait_start.elapsed();
                *next = (*next + 1) % outputs.len();
                match msg {
                    Ok(Parsed::Record {
                        variant,
                        line_len,
                        parse_time,
                    }) => {
                        self.timing.parse_time += parse_time;
                        Step::Record(variant, line_len)
                    }
                    Ok(Parsed::End(end)) => Step::End(end),
                    Err(_) => Step::Stopped,
                }
            }
        };

        match step {
            Step::Record(variant, line_len) => {
                let variant = variant?;
                self.timing.variant_count += 1;
                self.timing.bytes_processed += line_len as u64;
                Ok(Some(variant))
            }
            Step::End(StreamEnd::Eof) => {
                self.eof = true;
                // Note: variant_count is tracked per-parse, lines should match
                self.stop_threads();
                Ok(None)
            }
            Step::End(StreamEnd::Error(e)) => {
                self.eof = true;
                bail!("Reader thread error: {}", e)
            }
            Step::Stopped => {
                self.eof = true;
                let panics = self.stop_threads();
                if panics.is_empty() {
                    bail!("a parse thread stopped before the end of the VCF");
                }
                bail!("a VCF reader thread panicked: {}", panics.join("; "))
            }
        }
    }

    /// Close the channels and join the threads, keeping the BGZF thread's timing; returns the
    /// reasons of any that panicked.
    fn stop_threads(&mut self) -> Vec<String> {
        // Closing the channels makes every blocked send fail, which ends the threads.
        let workers = match self.source.take() {
            Some(Source::Parsed { workers, .. }) => workers,
            _ => Vec::new(),
        };
        let mut panics = Vec::new();
        for worker in workers {
            let name = worker.thread().name().unwrap_or("parse thread").to_string();
            if let Err(payload) = worker.join() {
                panics.push(format!("{name}: {}", panic_reason(payload)));
            }
        }
        if let Some(reader) = self.reader_thread.take() {
            match reader.join() {
                Ok(stats) => {
                    self.bgzf_timing = stats.bgzf;
                    self.timing.producer_read_time = stats.read_time;
                    self.timing.producer_send_wait = stats.send_wait;
                }
                Err(payload) => panics.push(format!("flash-bgzf: {}", panic_reason(payload))),
            }
        }
        panics
    }

    /// The region has ended: stop the threads now, freeing the lines and records they hold.
    fn stop_at_region_end(&mut self) {
        let panics = self.stop_threads();
        if !panics.is_empty() {
            // Only records past the region were left; the region's records are all returned.
            log::warn!("a VCF reader thread panicked after the region ended: {}", panics.join("; "));
        }
    }
}

impl VariantReader for TheFlashVcfReaderParallel {
    fn samples(&self) -> Vec<String> {
        if let Some(ref filter) = self.sample_filter {
            filter
                .iter()
                .filter_map(|&idx| self.header.sample_name(idx).map(|s| s.to_string()))
                .collect()
        } else {
            self.header.samples.clone()
        }
    }

    fn sample_count(&self) -> usize {
        if let Some(ref filter) = self.sample_filter {
            filter.len()
        } else {
            self.header.sample_count
        }
    }

    fn subset_samples(&mut self, sample_ids: &HashSet<String>) -> Result<Vec<String>> {
        self.check_not_started("the sample subset")?;
        let mut indices: Vec<usize> = Vec::new();
        let mut found_names: Vec<String> = Vec::new();

        for (idx, name) in self.header.samples.iter().enumerate() {
            if sample_ids.contains(name) {
                indices.push(idx);
                found_names.push(name.clone());
            }
        }

        if indices.is_empty() {
            bail!("No samples from the sample list were found in the VCF file");
        }

        log::info!(
            "TheFlashVcfReaderParallel: subsetting to {} samples (from {})",
            indices.len(),
            self.header.sample_count
        );

        let mut mask = vec![false; self.header.sample_count];
        for &idx in &indices {
            mask[idx] = true;
        }
        self.parser.set_sample_mask(mask);
        self.sample_filter = Some(indices);
        self.output_sample_count = found_names.len();

        Ok(found_names)
    }

    fn set_region(&mut self, chrom: &str, start: u64, end: u64) -> Result<()> {
        // Store the region for filtering during iteration
        self.region = Some((chrom.to_string(), start, end));
        self.past_region = false;

        // Load tabix/CSI index if not already loaded (required for region queries)
        if self.tabix_resolver.is_none() {
            self.tabix_resolver = Some(TabixResolver::for_vcf(&self.path).with_context(|| {
                format!(
                    "Index file required for region queries on {}. \
                     Please create a tabix (.tbi) or CSI (.csi) index using: \
                     tabix -p vcf {} \
                     or \
                     bcftools index -c {}",
                    self.path.display(),
                    self.path.display(),
                    self.path.display()
                )
            })?);

            log::info!(
                "Loaded {:?} index: {:?}",
                self.tabix_resolver.as_ref().unwrap().index_type(),
                self.tabix_resolver.as_ref().unwrap().index_path()
            );
        }

        // Use the tabix index to resolve the region to a virtual position
        let resolver = self.tabix_resolver.as_ref().unwrap();

        // The search for the region's first record uses its own reader; the background thread
        // opens another one and seeks to the result.
        let mut bgzf = BgzfReader::new(&self.path)?;
        match resolver.region_start(&mut bgzf, chrom, start, end) {
            Ok(Some(vpos)) => {
                log::info!(
                    "Resolved region {}:{}-{} to virtual position {}",
                    chrom,
                    start,
                    end,
                    vpos
                );

                // Store the seek position for the background thread to use
                if let Ok(mut lock) = self.seek_position.lock() {
                    *lock = Some(vpos);
                }
            }
            Ok(None) => {
                log::info!(
                    "No record starts in region {}:{}-{}, empty result expected",
                    chrom,
                    start,
                    end
                );
                // Mark past_region to return empty results immediately
                self.past_region = true;
            }
            Err(e) => {
                bail!(
                    "Failed to resolve region {}:{}-{} using tabix index: {}",
                    chrom,
                    start,
                    end,
                    e
                );
            }
        }

        Ok(())
    }

    fn next_variant(&mut self) -> Result<Option<UnifiedVariant>> {
        if self.eof || self.past_region {
            return Ok(None);
        }

        // Spawn the background thread lazily on first read
        // This allows set_region() to be called before the thread starts,
        // so the seek position can be communicated to it
        if !self.thread_spawned {
            self.spawn_reader_thread()?;
        }

        while let Some(variant) = self.next_record()? {
            // Apply region filter if active
            if let Some((ref region_chrom, region_start, region_end)) = self.region {
                // Check chromosome
                if variant.chrom != *region_chrom {
                    // If we've already seen the target chromosome and now we're past it, we're done
                    if self.past_region {
                        self.eof = true;
                        self.stop_at_region_end();
                        return Ok(None);
                    }
                    // Otherwise, skip this variant (different chromosome)
                    continue;
                }

                // Check position
                if variant.pos < region_start as u32 {
                    continue; // Before region
                }
                if variant.pos > region_end as u32 {
                    self.past_region = true;
                    self.stop_at_region_end();
                    return Ok(None); // Past region
                }
            }

            return Ok(Some(variant));
        }
        Ok(None)
    }

    fn supports_regions(&self) -> bool {
        true // Region queries now supported via filtering
    }

    fn supports_vcf_output(&self) -> bool {
        false
    }

    fn enable_rnc(&mut self) -> Result<()> {
        self.check_not_started("RNC reporting")?;
        self.parser.enable_rnc();
        Ok(())
    }

    fn header_lines(&self) -> Vec<Vec<u8>> {
        self.header_lines.clone()
    }

    fn disable_passthrough(&mut self) -> Result<()> {
        self.check_not_started("dropping the pass-through samples")?;
        self.parser.disable_passthrough();
        Ok(())
    }
}

impl Drop for TheFlashVcfReaderParallel {
    fn drop(&mut self) {
        self.stop_threads();
    }
}

/// The message of a thread's panic.
fn panic_reason(payload: Box<dyn std::any::Any + Send>) -> String {
    payload
        .downcast_ref::<&str>()
        .map(|s| s.to_string())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "unknown panic".to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    const MIB: usize = 1 << 20;

    /// Large cohort exports have lines of a few MB on average and tens of MB at the longest. A
    /// buffer that held one of the
    /// long lines must not go back into use, or every reused buffer ends up that large.
    #[test]
    fn oversized_line_buffers_are_not_reused() {
        let (tx, rx) = mpsc::channel();
        let mut buffers = LineBuffers::new(rx);
        for _ in 0..100 {
            buffers.note_line(2 * MIB);
        }
        assert_eq!(buffers.limit(), 8 * MIB);
        tx.send(Vec::with_capacity(116 * MIB)).unwrap();
        assert_eq!(buffers.take().capacity(), 0);
        tx.send(Vec::with_capacity(6 * MIB)).unwrap();
        assert!(buffers.take().capacity() >= 6 * MIB);
        assert_eq!(buffers.released(), 1);
        // none back from the parser: a new one
        assert_eq!(buffers.take().capacity(), 0);
    }

    /// The limit follows the mean line length (lines grow with the number of samples), and is
    /// at least 4 MiB.
    #[test]
    fn kept_capacity_follows_the_mean_line() {
        let (tx, rx) = mpsc::channel();
        let mut buffers = LineBuffers::new(rx);
        assert_eq!(buffers.limit(), 4 * MIB);
        buffers.note_line(100);
        assert_eq!(buffers.limit(), 4 * MIB);
        for _ in 0..9 {
            buffers.note_line(5 * MIB);
        }
        // mean (100 + 9 × 5 MiB) / 10, times 4
        assert_eq!(buffers.limit(), (100 + 45 * MIB) * 4 / 10);
        tx.send(Vec::with_capacity(17 * MIB)).unwrap();
        assert!(buffers.take().capacity() >= 17 * MIB);
        assert_eq!(buffers.released(), 0);
    }
    use crate::flash_vcf::test_support::{
        three_sample_vcf, write_bgzf_vcf, VAROCO_FORMAT, VAROCO_SAMPLES,
    };
    use crate::flash_vcf::test_support::{
        region_positions, seek_expected, write_seek_vcf, SEEK_REGIONS,
    };

    #[test]
    fn region_reads_match_a_full_scan() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        for &(chrom, start, end) in SEEK_REGIONS {
            let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
            assert_eq!(
                region_positions(&mut reader, chrom, start, end),
                seek_expected(chrom, start, end),
                "{chrom}:{start}-{end}"
            );
        }
    }

    /// The index's first chunk for chr1:3000000 holds the record at 1,048,575 (see `seek_records`):
    /// the reader must jump to the region's own records, not parse the ~9,800 records in between.
    #[test]
    fn region_read_parses_only_the_region_records() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
        let got = region_positions(&mut reader, "chr1", 3_000_000, 3_001_000);
        assert_eq!(got, seek_expected("chr1", 3_000_000, 3_001_000));
        // the region's records and the first record past its end
        assert_eq!(reader.timing().variant_count, got.len() as u64 + 1);
    }

    /// chr1:8001000-8002000 has index chunks (the straddling record and the deletion at 8,000,000)
    /// but no record starts in it: nothing is parsed, and the reader does not read on into chr2.
    #[test]
    fn region_with_no_record_starting_in_it_parses_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
        assert!(region_positions(&mut reader, "chr1", 8_001_000, 8_002_000).is_empty());
        assert_eq!(reader.timing().variant_count, 0);
    }

    fn open(dir: &tempfile::TempDir, format: &str, samples: [&str; 3]) -> TheFlashVcfReaderParallel {
        let path = write_bgzf_vcf(dir.path(), &three_sample_vcf(format, samples));
        TheFlashVcfReaderParallel::new(path).unwrap()
    }

    #[test]
    fn enable_rnc_fills_rnc_empty() {
        let dir = tempfile::tempdir().unwrap();
        let mut reader = open(&dir, VAROCO_FORMAT, VAROCO_SAMPLES);
        reader.enable_rnc().unwrap();
        let v = reader.next_variant().unwrap().unwrap();
        assert_eq!(v.rnc_empty, Some(vec![0b11, 0b10, 0]));
    }

    /// The raw samples are kept for VCF output unless the caller says it writes none.
    #[test]
    fn passthrough_is_kept_unless_disabled() {
        let dir = tempfile::tempdir().unwrap();
        let mut reader = open(&dir, VAROCO_FORMAT, VAROCO_SAMPLES);
        assert!(reader.next_variant().unwrap().unwrap().passthrough.is_some());

        let mut reader = open(&dir, VAROCO_FORMAT, VAROCO_SAMPLES);
        reader.disable_passthrough().unwrap();
        let v = reader.next_variant().unwrap().unwrap();
        assert!(v.passthrough.is_none());
        assert_eq!(v.gt.1.len(), 6);
    }

    #[test]
    fn rnc_absent_by_default() {
        let dir = tempfile::tempdir().unwrap();
        let mut reader = open(&dir, VAROCO_FORMAT, VAROCO_SAMPLES);
        let v = reader.next_variant().unwrap().unwrap();
        assert_eq!(v.rnc_empty, None);
    }

    #[test]
    fn enable_rnc_without_rnc_field_errors_on_first_record() {
        let dir = tempfile::tempdir().unwrap();
        let mut reader = open(
            &dir,
            "GT:DP:GQ",
            ["./.:3:5", "./.:3:5", "0/1:3:5"],
        );
        reader.enable_rnc().unwrap();
        let err = reader.next_variant().unwrap_err();
        assert!(err.to_string().contains("RNC"), "got: {err}");
    }

    fn repo_file(rel: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join(rel)
    }

    /// Every record `reader` returns, in order, as text (`UnifiedVariant` has no `PartialEq`;
    /// its `Debug` shows every field).
    fn drain(reader: &mut TheFlashVcfReaderParallel) -> Vec<String> {
        let mut out = Vec::new();
        while let Some(v) = reader.next_variant().unwrap() {
            out.push(format!("{v:?}"));
        }
        out
    }

    fn assert_same_records(got: &[String], want: &[String], what: &str) {
        assert_eq!(got.len(), want.len(), "{what}: record count");
        if let Some(i) = (0..got.len()).find(|&i| got[i] != want[i]) {
            panic!("{what}: record {i} differs:\n got {}\nwant {}", got[i], want[i]);
        }
    }

    /// The same records, in file order, for every thread count, with and without the parsing
    /// settings (RNC, sample subset, no pass-through) that the threads each get a copy of.
    #[test]
    fn parse_threads_give_the_same_records_in_order() {
        let masked = repo_file("tests/data/varoco/masked.vcf.gz");
        let comprehensive = repo_file("test_data/comprehensive_test.vcf.gz");
        let subset = |r: &mut TheFlashVcfReaderParallel| {
            let keep: HashSet<String> = r.samples().into_iter().step_by(3).collect();
            r.enable_rnc().unwrap();
            r.subset_samples(&keep).unwrap();
            r.disable_passthrough().unwrap();
        };
        let none = |_: &mut TheFlashVcfReaderParallel| {};
        let cases: [(&Path, &dyn Fn(&mut TheFlashVcfReaderParallel), &str); 3] = [
            (&masked, &none, "masked"),
            (&masked, &subset, "masked, RNC + subset + no pass-through"),
            (&comprehensive, &none, "comprehensive_test"),
        ];
        for (path, setup, name) in cases {
            let read = |threads: usize| {
                let mut reader = TheFlashVcfReaderParallel::new(path).unwrap();
                reader.set_parse_threads(threads).unwrap();
                setup(&mut reader);
                drain(&mut reader)
            };
            let want = read(1);
            assert!(want.len() > 300, "{name}: fixture too small ({})", want.len());
            for threads in 2..=5 {
                assert_same_records(&read(threads), &want, &format!("{name}, {threads} threads"));
            }
        }
    }

    /// `n` records on chr1 at 100, 200, ...; `sample(i)` gives record i's FORMAT and three sample
    /// columns.
    fn records_vcf(n: usize, sample: impl Fn(usize) -> (String, [String; 3])) -> String {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n",
        );
        for i in 0..n {
            let (format, s) = sample(i);
            text += &format!(
                "chr1\t{}\t.\tA\tC\t50\tPASS\t.\t{format}\t{}\t{}\t{}\n",
                (i + 1) * 100,
                s[0],
                s[1],
                s[2]
            );
        }
        text
    }

    fn plain(_: usize) -> (String, [String; 3]) {
        ("GT:DP:GQ".into(), ["0/1:10:30".into(), "0/0:12:40".into(), "./.:0:0".into()])
    }

    #[test]
    fn more_parse_threads_than_records() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_bgzf_vcf(dir.path(), &records_vcf(3, plain));
        let mut reader = TheFlashVcfReaderParallel::new(path).unwrap();
        reader.set_parse_threads(8).unwrap();
        let mut got = Vec::new();
        while let Some(v) = reader.next_variant().unwrap() {
            got.push(v.pos);
        }
        assert_eq!(got, vec![100, 200, 300]);
        assert!(reader.next_variant().unwrap().is_none());
    }

    /// Each thread keeps its own FORMAT parser: with FORMAT changing on alternate records, every
    /// thread sees both FORMATs.
    #[test]
    fn format_change_between_records_with_threads() {
        let dir = tempfile::tempdir().unwrap();
        let alternating = |i: usize| -> (String, [String; 3]) {
            if i % 2 == 0 {
                ("GT:DP:GQ".into(), [format!("0/1:{i}:30"), "0/0:12:40".into(), "./.:0:0".into()])
            } else {
                ("GQ:AD:GT:DP".into(), ["31:4,5:1/1:9".into(), format!("41:7,0:0/0:{i}"), "0:.:./.:.".into()])
            }
        };
        let path = write_bgzf_vcf(dir.path(), &records_vcf(10, alternating));
        let read = |threads: usize| {
            let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
            reader.set_parse_threads(threads).unwrap();
            drain(&mut reader)
        };
        let want = read(1);
        assert_eq!(want.len(), 10);
        assert_same_records(&read(3), &want, "3 threads");
        // the FORMAT really changed: DP of S1 is the record index on even records, 9 on odd ones
        let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
        reader.set_parse_threads(3).unwrap();
        let dp: Vec<i32> = (0..4).map(|_| reader.next_variant().unwrap().unwrap().dp[0]).collect();
        assert_eq!(dp, vec![0, 9, 2, 9]);
    }

    #[test]
    fn parse_error_is_reported_at_its_record() {
        let dir = tempfile::tempdir().unwrap();
        let text = records_vcf(9, plain).replace("chr1\t500\t", "chr1\tx500\t");
        let path = write_bgzf_vcf(dir.path(), &text);
        let first_error = |threads: usize| {
            let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
            reader.set_parse_threads(threads).unwrap();
            let mut positions = Vec::new();
            loop {
                match reader.next_variant() {
                    Ok(Some(v)) => positions.push(v.pos),
                    Ok(None) => panic!("{threads} threads: no error, read {positions:?}"),
                    Err(e) => return (positions, format!("{e:#}")),
                }
            }
        };
        let (positions, err) = first_error(3);
        assert_eq!(positions, vec![100, 200, 300, 400]);
        assert!(err.contains("x500"), "{err}");
        assert_eq!(first_error(1), (positions, err));
    }

    /// The region's records, then the end; dropping the reader with the threads still holding
    /// the rest of the file returns (it does not wait for them forever).
    #[test]
    fn region_end_with_threads_stops_cleanly() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        for &(chrom, start, end) in SEEK_REGIONS {
            let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
            reader.set_parse_threads(3).unwrap();
            assert_eq!(
                region_positions(&mut reader, chrom, start, end),
                seek_expected(chrom, start, end),
                "{chrom}:{start}-{end}"
            );
        }
        // after the region chr1 has ~9,750 more records, far more than the channels hold
        let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
        reader.set_parse_threads(3).unwrap();
        let got = region_positions(&mut reader, "chr1", 1_048_700, 1_048_900);
        assert_eq!(got, vec![("chr1".to_string(), 1_048_700), ("chr1".to_string(), 1_048_900)]);
        assert!(reader.next_variant().unwrap().is_none());
        let (done_tx, done_rx) = mpsc::channel();
        thread::spawn(move || {
            drop(reader);
            let _ = done_tx.send(());
        });
        done_rx
            .recv_timeout(Duration::from_secs(20))
            .expect("dropping the reader did not return within 20 s");
    }

    /// A region read stops before the end of the file, and the BGZF thread's timing is still
    /// reported (it reached the main thread only with the end of file, so every split job logged
    /// a read time of 0).
    #[test]
    fn region_read_reports_the_reader_thread_timing() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        for threads in [1, 3] {
            let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
            reader.set_parse_threads(threads).unwrap();
            let got = region_positions(&mut reader, "chr1", 1_048_700, 1_048_900);
            assert_eq!(got.len(), 2);
            assert!(reader.bgzf_timing().is_some(), "{threads} threads: no BGZF timing");
            assert!(
                reader.timing().producer_read_time > Duration::ZERO,
                "{threads} threads: no read time"
            );
        }
    }

    #[test]
    fn settings_after_first_record_are_errors() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_bgzf_vcf(dir.path(), &records_vcf(3, plain));
        let mut reader = TheFlashVcfReaderParallel::new(&path).unwrap();
        let zero = reader.set_parse_threads(0).unwrap_err().to_string();
        assert!(zero.contains("at least 1"), "{zero}");
        reader.next_variant().unwrap().unwrap();
        let keep: HashSet<String> = ["S1".to_string()].into_iter().collect();
        let errors = [
            reader.subset_samples(&keep).unwrap_err().to_string(),
            reader.enable_rnc().unwrap_err().to_string(),
            reader.disable_passthrough().unwrap_err().to_string(),
            reader.set_parse_threads(2).unwrap_err().to_string(),
        ];
        for err in errors {
            assert!(err.contains("before the first record"), "{err}");
        }
        // the reader still works
        assert_eq!(reader.next_variant().unwrap().unwrap().pos, 200);
    }

    #[test]
    fn rnc_follows_sample_subset() {
        let dir = tempfile::tempdir().unwrap();
        let mut reader = open(&dir, VAROCO_FORMAT, VAROCO_SAMPLES);
        reader.enable_rnc().unwrap();
        let keep: HashSet<String> = ["S1", "S3"].iter().map(|s| s.to_string()).collect();
        reader.subset_samples(&keep).unwrap();
        let v = reader.next_variant().unwrap().unwrap();
        assert_eq!(v.rnc_empty, Some(vec![0b11, 0]));
    }
}
