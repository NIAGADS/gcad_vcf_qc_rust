//! High-performance VCF writer using double buffering and ISA-L compression.
//!
//! This module implements a streaming VCF writer that uses:
//! - Double buffering to overlap data generation with compression
//! - ISA-L for fast BGZF block compression
//! - Crossbeam channels for lock-free communication between threads
//! - Optional Rayon parallel compression (configurable thread count)
//!
//! Performance characteristics:
//! - ISA-L provides 2-3x faster compression than standard gzip implementations
//! - Double buffering allows the main thread to continue generating data while
//!   the compression thread processes the previous buffer
//! - Single-threaded compression (default) performs best in benchmarks
//! - Multi-threading available via --compression-threads but typically adds overhead

use anyhow::{Context, Result};
use crossbeam_channel::{bounded, Receiver, Sender};
use isal::{compress_into, Codec, CompressionLevel};
use noodles_bgzf as bgzf;
use noodles_core::Position;
use noodles_csi as csi;
use noodles_csi::binning_index::index::header::{Format, ReferenceSequenceNames};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex;
use noodles_csi::binning_index::index::Header;
use noodles_csi::binning_index::Indexer;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::thread::{self, JoinHandle};

use crate::s3_upload::{S3Path, S3Uploader};

/// Timing statistics for VCF writing pipeline (in microseconds)
#[derive(Default)]
pub struct WriterTimingStats {
    /// Time main thread spent waiting to send data to compressor (back-pressure)
    pub send_wait_us: AtomicU64,
    /// Time compressor spent waiting for data from main thread
    pub compress_wait_us: AtomicU64,
    /// Time spent in actual compression
    pub compress_time_us: AtomicU64,
    /// Bytes compressed (uncompressed size)
    pub bytes_compressed: AtomicU64,
}

impl WriterTimingStats {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn log_summary(&self, total_duration: std::time::Duration) {
        let send_wait = self.send_wait_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let compress_wait = self.compress_wait_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let compress_time = self.compress_time_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let bytes = self.bytes_compressed.load(Ordering::Relaxed);
        let total = total_duration.as_secs_f64();

        let compress_throughput = if compress_time > 0.0 {
            bytes as f64 / (1024.0 * 1024.0) / compress_time
        } else {
            0.0
        };

        log::info!("VCF Writer Timing Breakdown:");
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!(
            "  Main thread send wait     {:>7.2}s  ({:>5.1}%)  [back-pressure from compressor]",
            send_wait,
            send_wait / total * 100.0
        );
        log::info!(
            "  Compressor wait for data  {:>7.2}s  ({:>5.1}%)  [idle, waiting for main thread]",
            compress_wait,
            compress_wait / total * 100.0
        );
        log::info!(
            "  Compression time          {:>7.2}s  ({:>5.1}%)  [{:.1} MB/s]",
            compress_time,
            compress_time / total * 100.0,
            compress_throughput
        );
        log::info!("────────────────────────────────────────────────────────────────");
    }
}

/// BGZF block size: maximum uncompressed data per block (65280 bytes)
/// This is less than 64KB to leave room for the BGZF header and trailer
const BGZF_BLOCK_SIZE: usize = 65280;

/// Buffer size for double buffering (4MB)
/// Larger buffers reduce channel communication overhead but increase latency
const BUFFER_SIZE: usize = 4 * 1024 * 1024;

/// BGZF EOF marker - a valid empty BGZF block
const BGZF_EOF: &[u8] = &[
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Batch size for indexed mode (~4MB worth of blocks)
const BATCH_SIZE_BLOCKS: usize = 64;

/// Record metadata for CSI index building
#[derive(Clone)]
struct RecordMeta {
    /// Chromosome/contig name
    chrom: String,
    /// Start position (1-based)
    start: u64,
    /// End position (1-based)
    end: u64,
    /// Offset within the uncompressed block
    uoffset: u16,
}

/// A BGZF block with its associated record metadata for indexed mode
struct BlockWithMeta {
    /// Uncompressed block data
    data: Vec<u8>,
    /// Records in this block (for index building)
    records: Vec<RecordMeta>,
}

/// Message type for communication between main thread and compression thread
enum WriteMsg {
    /// Data chunk to be compressed and written (non-indexed mode)
    Data(Vec<u8>),
    /// Batch of blocks with metadata (indexed mode)
    IndexedBatch(Vec<BlockWithMeta>),
    /// Signal to finish compression and flush
    Finish,
}

/// Create a BGZF block from uncompressed data using ISA-L compression.
///
/// BGZF format:
/// - 18 bytes header (gzip header with BGZF extra field)
/// - Compressed data (deflate)
/// - 8 bytes trailer (CRC32 + ISIZE)
fn create_bgzf_block(data: &[u8]) -> Result<Vec<u8>> {
    // Allocate output buffer for compressed data (worst case: uncompressible data is same size)
    let mut compressed_buf = vec![0u8; data.len() + 128];

    // Compress using ISA-L with level 3 (fast compression, good ratio)
    // Use Deflate codec for raw deflate output (we build the BGZF wrapper manually)
    let compressed_len = compress_into(data, &mut compressed_buf, CompressionLevel::Three, Codec::Deflate)
        .context("ISA-L compression failed")?;

    // Trim to actual compressed size
    compressed_buf.truncate(compressed_len);
    let compressed = compressed_buf;

    // Calculate total block size (must fit in u16)
    // BSIZE = block size - 1 (per BGZF spec)
    let block_size = 18 + compressed.len() + 8;
    if block_size > 65536 {
        anyhow::bail!("BGZF block too large: {} bytes", block_size);
    }
    let bsize = (block_size - 1) as u16;

    // Allocate output buffer
    let mut block = Vec::with_capacity(block_size);

    // Write BGZF header (18 bytes)
    block.extend_from_slice(&[
        0x1f, 0x8b, // gzip magic number
        0x08,       // compression method (deflate)
        0x04,       // flags (FEXTRA)
        0x00, 0x00, 0x00, 0x00, // mtime (not used)
        0x00,       // extra flags
        0xff,       // OS (unknown)
        0x06, 0x00, // extra field length (6 bytes)
        0x42, 0x43, // BGZF subfield ID ("BC")
        0x02, 0x00, // subfield length (2 bytes)
    ]);
    // BSIZE (block size - 1)
    block.push((bsize & 0xff) as u8);
    block.push(((bsize >> 8) & 0xff) as u8);

    // Write compressed data
    block.extend_from_slice(&compressed);

    // Write CRC32 and ISIZE trailer (8 bytes)
    let crc = crc32fast::hash(data);
    block.extend_from_slice(&crc.to_le_bytes());
    block.extend_from_slice(&(data.len() as u32).to_le_bytes());

    Ok(block)
}

/// Split data into BGZF-sized blocks
fn split_into_blocks(data: &[u8]) -> Vec<&[u8]> {
    data.chunks(BGZF_BLOCK_SIZE).collect()
}

/// High-performance VCF writer using double buffering and ISA-L compression.
///
/// # Architecture
///
/// ```text
/// Main Thread          Channel         Compressor Thread        Output
/// ───────────        ──────────        ─────────────────        ──────
/// Generate data → send Data(4MB) → receive Data → compress → write to
/// Fill buffer 1                                    blocks       file
///      ↓
///      swap to buffer 2 (while 1 is being compressed)
///      ↓
///      fill buffer 2
///      ↓
///      send Data(4MB) → receive Data → compress → write
/// ```
pub struct DoubleBufferVcfWriter {
    /// Channel sender for data chunks
    sender: Option<Sender<WriteMsg>>,
    /// Handle to the compression thread
    writer_handle: Option<JoinHandle<Result<()>>>,
    /// Current buffer being filled
    buffer: Vec<u8>,
    /// Output path for reference
    output_path: PathBuf,
    /// Number of compression threads
    threads: usize,
    /// Count of variants written
    written_count: usize,
    /// Total bytes written (uncompressed)
    bytes_written: usize,
}

impl DoubleBufferVcfWriter {
    /// Create a new double-buffer VCF writer.
    ///
    /// # Arguments
    /// * `output_path` - Path to the output .vcf.gz file
    /// * `threads` - Number of compression threads (0 = auto-detect, 1 = single-threaded recommended)
    ///
    /// # Returns
    /// A new writer ready to accept VCF data
    pub fn new(output_path: &PathBuf, threads: usize) -> Result<Self> {
        let threads = if threads == 0 {
            num_cpus::get()
        } else {
            threads
        };

        log::info!(
            "Initializing DoubleBufferVcfWriter for {:?} with {} compression thread(s)",
            output_path,
            threads
        );

        // Create bounded channel (capacity 2 for double buffering)
        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        // Clone path for the writer thread
        let output_path_clone = output_path.clone();

        // Spawn the compression/writer thread with larger stack size
        // (ISA-L and rayon may need extra stack space)
        let writer_handle = thread::Builder::new()
            .name("isal-writer".into())
            .stack_size(8 * 1024 * 1024) // 8MB stack
            .spawn(move || -> Result<()> {
            // Create output file
            let file = File::create(&output_path_clone)
                .context(format!("Failed to create output file: {:?}", output_path_clone))?;
            let mut writer = BufWriter::with_capacity(1024 * 1024, file);

            // Configure rayon thread pool for compression workers
            // Use larger stack size for ISA-L compression
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .stack_size(4 * 1024 * 1024) // 4MB stack per worker
                .build()
                .context("Failed to create rayon thread pool")?;

            pool.install(|| {
                loop {
                    match rx.recv() {
                        Ok(WriteMsg::Data(data)) => {
                            // Split into BGZF blocks
                            let blocks = split_into_blocks(&data);

                            // Compress blocks in parallel
                            let compressed_blocks: Vec<Vec<u8>> = blocks
                                .into_par_iter()
                                .map(|block| create_bgzf_block(block).unwrap())
                                .collect();

                            // Write blocks sequentially
                            for block in compressed_blocks {
                                writer.write_all(&block)?;
                            }
                        }
                        Ok(WriteMsg::Finish) => {
                            // Write BGZF EOF marker
                            writer.write_all(BGZF_EOF)?;
                            writer.flush()?;
                            break;
                        }
                        Ok(WriteMsg::IndexedBatch(_)) => {
                            // IndexedBatch not supported in DoubleBufferVcfWriter
                            unreachable!("IndexedBatch not supported in non-indexed mode")
                        }
                        Err(_) => {
                            // Channel closed unexpectedly
                            break;
                        }
                    }
                }
                Ok(())
            })
        }).context("Failed to spawn compression thread")?;

        Ok(Self {
            sender: Some(tx),
            writer_handle: Some(writer_handle),
            buffer: Vec::with_capacity(BUFFER_SIZE),
            output_path: output_path.clone(),
            threads,
            written_count: 0,
            bytes_written: 0,
        })
    }

    /// Write the VCF header to the output.
    /// This should be called before writing any variants.
    pub fn write_header(&mut self, header: &str) -> Result<()> {
        self.buffer.extend_from_slice(header.as_bytes());
        self.bytes_written += header.len();
        Ok(())
    }

    /// Write a VCF line (variant record) to the output.
    /// Data is buffered and sent to the compression thread when the buffer is full.
    pub fn write_line(&mut self, line: &str) -> Result<()> {
        let line_bytes = line.as_bytes();

        // Check if adding this line would overflow the buffer
        if self.buffer.len() + line_bytes.len() > BUFFER_SIZE {
            // Send current buffer to compression thread
            self.flush_buffer()?;
        }

        // Add line to buffer
        self.buffer.extend_from_slice(line_bytes);
        self.bytes_written += line_bytes.len();
        self.written_count += 1;

        Ok(())
    }

    /// Write raw bytes to the output.
    /// Useful for pre-formatted VCF lines.
    pub fn write_bytes(&mut self, data: &[u8]) -> Result<()> {
        // Check if adding this data would overflow the buffer
        if self.buffer.len() + data.len() > BUFFER_SIZE {
            // Send current buffer to compression thread
            self.flush_buffer()?;
        }

        // Add data to buffer
        self.buffer.extend_from_slice(data);
        self.bytes_written += data.len();

        Ok(())
    }

    /// Flush the current buffer to the compression thread.
    fn flush_buffer(&mut self) -> Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }

        // Take the current buffer and replace with a new one
        let data = std::mem::replace(&mut self.buffer, Vec::with_capacity(BUFFER_SIZE));

        // Send to compression thread
        if let Some(ref sender) = self.sender {
            sender
                .send(WriteMsg::Data(data))
                .context("Failed to send data to compression thread")?;
        }

        Ok(())
    }

    /// Finalize the VCF output.
    /// This flushes any remaining data, sends the finish signal,
    /// and waits for the compression thread to complete.
    pub fn finalize(mut self) -> Result<()> {
        log::info!(
            "Finalizing DoubleBufferVcfWriter: {} variants, {} bytes (uncompressed)",
            self.written_count,
            self.bytes_written
        );

        // Flush any remaining data
        self.flush_buffer()?;

        // Send finish signal
        if let Some(sender) = self.sender.take() {
            sender
                .send(WriteMsg::Finish)
                .context("Failed to send finish signal")?;
        }

        // Wait for compression thread to complete
        if let Some(handle) = self.writer_handle.take() {
            log::info!("Waiting for compression thread to finish...");
            match handle.join() {
                Ok(result) => result?,
                Err(e) => anyhow::bail!("Compression thread panicked: {:?}", e),
            }
        }

        log::info!("VCF output complete: {:?}", self.output_path);
        Ok(())
    }

    /// Get the number of variants written.
    pub fn written_count(&self) -> usize {
        self.written_count
    }

    /// Get the total bytes written (uncompressed).
    pub fn bytes_written(&self) -> usize {
        self.bytes_written
    }

    /// Get the output path.
    pub fn output_path(&self) -> &PathBuf {
        &self.output_path
    }
}

/// Output mode for the S3VcfWriter
enum OutputMode {
    /// Accumulate compressed data in memory (for local file or small S3 uploads)
    Memory,
    /// Stream compressed data to S3 multipart upload (for large files)
    StreamingS3,
}

/// Result from the compressor thread
enum CompressorResult {
    /// Compressed data accumulated in memory
    MemoryBuffer(Vec<u8>),
    /// Bytes uploaded to S3 (data already streamed)
    S3Uploaded(u64),
}

/// Streaming S3-enabled VCF writer using double buffering and ISA-L compression.
///
/// This struct provides high-performance, memory-efficient VCF compression with
/// two modes of operation:
///
/// # Memory Mode (for local files or small uploads)
///
/// Data is compressed in 4MB chunks and accumulated in memory.
/// Suitable for files that fit in RAM when compressed.
///
/// # Streaming S3 Mode (for large files)
///
/// Data is compressed in 4MB chunks, accumulated to ~16MB parts,
/// and uploaded to S3 immediately. Memory usage stays bounded at ~50MB
/// regardless of file size.
///
/// # Architecture (Streaming S3 Mode)
///
/// ```text
/// Main Thread         Compressor Thread        S3 Uploader Thread
/// ───────────         ─────────────────        ──────────────────
/// write_bytes() →     compress to BGZF →       upload_part() →
///   4MB buffer          16MB part buffer         S3 multipart
///      ↓                     ↓                        ↓
///   continue              continue                 continue
/// ```
///
/// # Memory Usage
///
/// - Memory mode: ~8MB uncompressed + full compressed output
/// - Streaming S3 mode: ~8MB uncompressed + ~32MB compressed parts ≈ 50MB total
pub struct S3VcfWriter {
    /// Channel sender for data chunks
    sender: Option<Sender<WriteMsg>>,
    /// Handle to the compression thread
    compressor_handle: Option<JoinHandle<Result<CompressorResult>>>,
    /// Current buffer being filled (non-indexed mode)
    buffer: Vec<u8>,
    /// Number of compression threads
    threads: usize,
    /// Total bytes written (uncompressed)
    bytes_written: usize,
    /// Count of lines written
    line_count: usize,
    /// Output mode
    output_mode: OutputMode,
    /// Start time for throughput calculation
    start_time: std::time::Instant,
    /// Number of chunks sent to compressor
    chunks_sent: usize,
    /// Last progress log time
    last_progress_log: std::time::Instant,
    /// Timing statistics shared with compressor thread
    timing_stats: Arc<WriterTimingStats>,
    // --- Indexed mode fields ---
    /// Whether indexed mode is enabled (concurrent index building)
    indexed_mode: bool,
    /// Current BGZF block being filled (indexed mode)
    current_block: Vec<u8>,
    /// Record metadata for current block (indexed mode)
    current_block_records: Vec<RecordMeta>,
    /// Pending blocks waiting to be batched (indexed mode)
    pending_blocks: Vec<BlockWithMeta>,
    /// S3 URI for index file (indexed mode)
    index_s3_uri: Option<String>,
}

impl S3VcfWriter {
    /// Create a new streaming S3-enabled VCF writer for local file output.
    ///
    /// This spawns a background compressor thread immediately, enabling
    /// streaming compression as data is written. Compressed data is
    /// accumulated in memory for later writing to file.
    ///
    /// # Arguments
    /// * `threads` - Number of compression threads (0 = auto-detect, 1 = single-threaded recommended)
    pub fn new(threads: usize) -> Self {
        let threads = if threads == 0 {
            num_cpus::get()
        } else {
            threads
        };

        log::info!(
            "Initializing S3VcfWriter (memory mode) with {} compression thread(s)",
            threads
        );

        // Create timing stats shared with compressor thread
        let timing_stats = WriterTimingStats::new();
        let timing_stats_clone = Arc::clone(&timing_stats);

        // Channel for sending data to compressor thread (capacity 2 for double buffering)
        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        // Spawn compressor thread that accumulates compressed output in memory
        let compressor_handle = thread::Builder::new()
            .name("isal-compressor".into())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || -> Result<CompressorResult> {
                // Pre-allocate output buffer (compressed data is typically smaller)
                let mut output = Vec::with_capacity(16 * 1024 * 1024);

                // Configure rayon thread pool for parallel block compression
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .stack_size(4 * 1024 * 1024)
                    .build()
                    .context("Failed to create rayon thread pool")?;

                pool.install(|| {
                    loop {
                        // Measure time waiting for data
                        let wait_start = std::time::Instant::now();
                        let msg = rx.recv();
                        let wait_time = wait_start.elapsed();
                        timing_stats_clone.compress_wait_us.fetch_add(
                            wait_time.as_micros() as u64,
                            Ordering::Relaxed,
                        );

                        match msg {
                            Ok(WriteMsg::Data(chunk)) => {
                                let chunk_size = chunk.len();

                                // Measure compression time
                                let compress_start = std::time::Instant::now();

                                // Split into BGZF blocks
                                let blocks = split_into_blocks(&chunk);

                                // Compress blocks in parallel
                                let compressed_blocks: Vec<Vec<u8>> = blocks
                                    .into_par_iter()
                                    .map(|block| create_bgzf_block(block).unwrap())
                                    .collect();

                                // Append to output buffer
                                for block in compressed_blocks {
                                    output.extend_from_slice(&block);
                                }

                                let compress_time = compress_start.elapsed();
                                timing_stats_clone.compress_time_us.fetch_add(
                                    compress_time.as_micros() as u64,
                                    Ordering::Relaxed,
                                );
                                timing_stats_clone.bytes_compressed.fetch_add(
                                    chunk_size as u64,
                                    Ordering::Relaxed,
                                );
                            }
                            Ok(WriteMsg::Finish) => {
                                // Write EOF marker
                                output.extend_from_slice(BGZF_EOF);
                                break;
                            }
                            Ok(WriteMsg::IndexedBatch(_)) => {
                                unreachable!("IndexedBatch not supported in memory mode")
                            }
                            Err(_) => break,
                        }
                    }
                    Ok(CompressorResult::MemoryBuffer(output))
                })
            })
            .expect("Failed to spawn compressor thread");

        let now = std::time::Instant::now();
        Self {
            sender: Some(tx),
            compressor_handle: Some(compressor_handle),
            buffer: Vec::with_capacity(BUFFER_SIZE),
            threads,
            bytes_written: 0,
            line_count: 0,
            output_mode: OutputMode::Memory,
            start_time: now,
            chunks_sent: 0,
            last_progress_log: now,
            timing_stats,
            // Indexed mode disabled for memory mode
            indexed_mode: false,
            current_block: Vec::new(),
            current_block_records: Vec::new(),
            pending_blocks: Vec::new(),
            index_s3_uri: None,
        }
    }

    /// Create a new memory-mode writer with indexed mode enabled (for testing).
    ///
    /// This is similar to `new()` but enables `indexed_mode` so that
    /// `write_record()` uses the indexed code path. Used for testing
    /// header ordering without requiring actual S3 access.
    #[cfg(test)]
    pub fn new_indexed_memory(threads: usize) -> Self {
        let threads = if threads == 0 {
            num_cpus::get()
        } else {
            threads
        };

        // Create timing stats shared with compressor thread
        let timing_stats = WriterTimingStats::new();
        let timing_stats_clone = Arc::clone(&timing_stats);

        // Channel for sending data to compressor thread
        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        // Spawn compressor thread - handles both regular Data messages and IndexedBatch
        let compressor_handle = thread::Builder::new()
            .name("isal-test-compressor".into())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || -> Result<CompressorResult> {
                let mut output = Vec::with_capacity(16 * 1024 * 1024);

                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .stack_size(4 * 1024 * 1024)
                    .build()
                    .context("Failed to create rayon thread pool")?;

                pool.install(|| {
                    loop {
                        let wait_start = std::time::Instant::now();
                        let msg = rx.recv();
                        let wait_time = wait_start.elapsed();
                        timing_stats_clone.compress_wait_us.fetch_add(
                            wait_time.as_micros() as u64,
                            Ordering::Relaxed,
                        );

                        match msg {
                            Ok(WriteMsg::Data(chunk)) => {
                                // Regular data (header) - compress normally
                                let blocks = split_into_blocks(&chunk);
                                let compressed_blocks: Vec<Vec<u8>> = blocks
                                    .into_par_iter()
                                    .map(|block| create_bgzf_block(block).unwrap())
                                    .collect();
                                for block in compressed_blocks {
                                    output.extend_from_slice(&block);
                                }
                            }
                            Ok(WriteMsg::IndexedBatch(blocks)) => {
                                // Indexed batch - compress blocks and append
                                let compressed_blocks: Vec<Vec<u8>> = blocks
                                    .into_par_iter()
                                    .map(|block| create_bgzf_block(&block.data).unwrap())
                                    .collect();
                                for block in compressed_blocks {
                                    output.extend_from_slice(&block);
                                }
                            }
                            Ok(WriteMsg::Finish) => {
                                output.extend_from_slice(BGZF_EOF);
                                break;
                            }
                            Err(_) => break,
                        }
                    }
                    Ok(CompressorResult::MemoryBuffer(output))
                })
            })
            .expect("Failed to spawn compressor thread");

        let now = std::time::Instant::now();
        Self {
            sender: Some(tx),
            compressor_handle: Some(compressor_handle),
            buffer: Vec::with_capacity(BUFFER_SIZE),
            threads,
            bytes_written: 0,
            line_count: 0,
            output_mode: OutputMode::Memory,
            start_time: now,
            chunks_sent: 0,
            last_progress_log: now,
            timing_stats,
            // Enable indexed mode for testing
            indexed_mode: true,
            current_block: Vec::with_capacity(BGZF_BLOCK_SIZE),
            current_block_records: Vec::new(),
            pending_blocks: Vec::new(),
            index_s3_uri: None,
        }
    }

    /// Create a new streaming S3 VCF writer for direct S3 upload.
    ///
    /// This spawns background threads for compression and S3 upload.
    /// Compressed data is uploaded to S3 in ~16MB parts as it's produced,
    /// keeping memory usage bounded regardless of file size.
    ///
    /// # Arguments
    /// * `s3_uri` - S3 URI in format s3://bucket/path/file.vcf.gz
    /// * `threads` - Number of compression threads (0 = auto-detect, 1 = recommended)
    ///
    /// # Returns
    /// * `Ok(Self)` - Writer ready to accept data
    /// * `Err` - Failed to initialize S3 multipart upload
    pub fn new_streaming_s3(s3_uri: &str, threads: usize) -> Result<Self> {
        use crate::s3_upload::StreamingS3Uploader;

        let threads = if threads == 0 {
            num_cpus::get()
        } else {
            threads
        };

        log::info!(
            "Initializing S3VcfWriter (streaming S3 mode) with {} compression thread(s)",
            threads
        );
        log::info!("Target: {}", s3_uri);

        // Create timing stats shared with compressor thread
        let timing_stats = WriterTimingStats::new();
        let timing_stats_clone = Arc::clone(&timing_stats);

        // Initialize S3 multipart upload (requires async)
        let rt = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .context("Failed to create tokio runtime")?;

        let s3_uploader = rt.block_on(async {
            StreamingS3Uploader::new(s3_uri).await
        })?;

        // Channel for sending data to compressor thread
        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        // Spawn compressor thread that streams to S3
        let compressor_handle = thread::Builder::new()
            .name("isal-s3-compressor".into())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || -> Result<CompressorResult> {
                // Move the S3 uploader into this thread
                let mut uploader = s3_uploader;

                // Configure rayon thread pool for parallel block compression
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .stack_size(4 * 1024 * 1024)
                    .build()
                    .context("Failed to create rayon thread pool")?;

                pool.install(|| {
                    loop {
                        // Measure time waiting for data
                        let wait_start = std::time::Instant::now();
                        let msg = rx.recv();
                        let wait_time = wait_start.elapsed();
                        timing_stats_clone.compress_wait_us.fetch_add(
                            wait_time.as_micros() as u64,
                            Ordering::Relaxed,
                        );

                        match msg {
                            Ok(WriteMsg::Data(chunk)) => {
                                let chunk_size = chunk.len();

                                // Measure compression time
                                let compress_start = std::time::Instant::now();

                                // Split into BGZF blocks
                                let blocks = split_into_blocks(&chunk);

                                // Compress blocks in parallel
                                let compressed_blocks: Vec<Vec<u8>> = blocks
                                    .into_par_iter()
                                    .map(|block| create_bgzf_block(block).unwrap())
                                    .collect();

                                // Stream compressed blocks to S3 uploader
                                for block in compressed_blocks {
                                    uploader.write(&block)?;
                                }

                                let compress_time = compress_start.elapsed();
                                timing_stats_clone.compress_time_us.fetch_add(
                                    compress_time.as_micros() as u64,
                                    Ordering::Relaxed,
                                );
                                timing_stats_clone.bytes_compressed.fetch_add(
                                    chunk_size as u64,
                                    Ordering::Relaxed,
                                );
                            }
                            Ok(WriteMsg::Finish) => {
                                // Write EOF marker
                                uploader.write(BGZF_EOF)?;
                                break;
                            }
                            Ok(WriteMsg::IndexedBatch(_)) => {
                                unreachable!("IndexedBatch not supported in non-indexed S3 mode")
                            }
                            Err(_) => {
                                // Channel closed unexpectedly - uploader will abort in Drop
                                anyhow::bail!("Compression channel closed unexpectedly");
                            }
                        }
                    }

                    // Finalize the S3 upload
                    let bytes_uploaded = uploader.finalize()?;
                    Ok(CompressorResult::S3Uploaded(bytes_uploaded))
                })
            })
            .context("Failed to spawn compressor thread")?;

        let now = std::time::Instant::now();
        Ok(Self {
            sender: Some(tx),
            compressor_handle: Some(compressor_handle),
            buffer: Vec::with_capacity(BUFFER_SIZE),
            threads,
            bytes_written: 0,
            line_count: 0,
            output_mode: OutputMode::StreamingS3,
            start_time: now,
            chunks_sent: 0,
            last_progress_log: now,
            timing_stats,
            // Indexed mode disabled for non-indexed streaming
            indexed_mode: false,
            current_block: Vec::new(),
            current_block_records: Vec::new(),
            pending_blocks: Vec::new(),
            index_s3_uri: None,
        })
    }

    /// Create a new indexed streaming S3 VCF writer with concurrent index building.
    ///
    /// This spawns background threads for compression, index building, and S3 upload.
    /// The CSI index is built concurrently as data is compressed, and uploaded
    /// to S3 after the VCF file is complete.
    ///
    /// # Arguments
    /// * `s3_uri` - S3 URI for the VCF file (s3://bucket/path/file.vcf.gz)
    /// * `threads` - Number of compression threads (0 = auto-detect, 1 = recommended)
    ///
    /// # Returns
    /// * `Ok(Self)` - Writer ready to accept data via `write_record()`
    /// * `Err` - Failed to initialize S3 multipart upload
    pub fn new_streaming_s3_indexed(s3_uri: &str, threads: usize) -> Result<Self> {
        use crate::s3_upload::StreamingS3Uploader;

        let threads = if threads == 0 {
            num_cpus::get()
        } else {
            threads
        };

        log::info!(
            "Initializing indexed S3VcfWriter (streaming S3 + CSI index) with {} compression thread(s)",
            threads
        );
        log::info!("Target VCF: {}", s3_uri);

        // Derive index URI from VCF URI
        let index_s3_uri = format!("{}.csi", s3_uri);
        log::info!("Target index: {}", index_s3_uri);

        // Create timing stats shared with compressor thread
        let timing_stats = WriterTimingStats::new();
        let timing_stats_clone = Arc::clone(&timing_stats);

        // Initialize S3 multipart upload
        let rt = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .context("Failed to create tokio runtime")?;

        let s3_uploader = rt.block_on(async {
            StreamingS3Uploader::new(s3_uri).await
        })?;

        // Channel for sending indexed batches to compressor thread
        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        // Clone index URI for the compressor thread
        let index_uri_for_thread = index_s3_uri.clone();

        // Spawn compressor thread that builds index and streams to S3
        let compressor_handle = thread::Builder::new()
            .name("isal-s3-indexed-compressor".into())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || -> Result<CompressorResult> {
                let mut uploader = s3_uploader;

                // Initialize CSI indexer
                let mut indexer = Indexer::<BinnedIndex>::default();
                let mut reference_sequence_names = ReferenceSequenceNames::new();

                // Track current file offset for virtual positions
                let mut current_offset: u64 = 0;

                // Configure rayon thread pool
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .stack_size(4 * 1024 * 1024)
                    .build()
                    .context("Failed to create rayon thread pool")?;

                pool.install(|| {
                    loop {
                        let wait_start = std::time::Instant::now();
                        let msg = rx.recv();
                        let wait_time = wait_start.elapsed();
                        timing_stats_clone.compress_wait_us.fetch_add(
                            wait_time.as_micros() as u64,
                            Ordering::Relaxed,
                        );

                        match msg {
                            Ok(WriteMsg::Data(chunk)) => {
                                // Non-indexed data (e.g., header) - just compress and write
                                let chunk_size = chunk.len();
                                let compress_start = std::time::Instant::now();

                                let blocks = split_into_blocks(&chunk);
                                let compressed_blocks: Vec<Vec<u8>> = blocks
                                    .into_par_iter()
                                    .map(|block| create_bgzf_block(block).unwrap())
                                    .collect();

                                for block in compressed_blocks {
                                    uploader.write(&block)?;
                                    current_offset += block.len() as u64;
                                }

                                timing_stats_clone.compress_time_us.fetch_add(
                                    compress_start.elapsed().as_micros() as u64,
                                    Ordering::Relaxed,
                                );
                                timing_stats_clone.bytes_compressed.fetch_add(
                                    chunk_size as u64,
                                    Ordering::Relaxed,
                                );
                            }
                            Ok(WriteMsg::IndexedBatch(blocks)) => {
                                // Indexed batch - compress, build index, write
                                let total_uncompressed: usize = blocks.iter().map(|b| b.data.len()).sum();
                                let compress_start = std::time::Instant::now();

                                // Compress blocks in parallel
                                let compressed_blocks: Vec<(Vec<u8>, Vec<RecordMeta>)> = blocks
                                    .into_par_iter()
                                    .map(|block| {
                                        let compressed = create_bgzf_block(&block.data).unwrap();
                                        (compressed, block.records)
                                    })
                                    .collect();

                                timing_stats_clone.compress_time_us.fetch_add(
                                    compress_start.elapsed().as_micros() as u64,
                                    Ordering::Relaxed,
                                );

                                // Write blocks and build index entries
                                for (compressed, records) in compressed_blocks {
                                    // Add records to index with correct virtual positions
                                    for meta in &records {
                                        let start_vpos = bgzf::VirtualPosition::try_from(
                                            (current_offset << 16) | (meta.uoffset as u64)
                                        ).unwrap();
                                        let end_vpos = bgzf::VirtualPosition::try_from(
                                            (current_offset << 16) | (meta.uoffset as u64 + 1)
                                        ).unwrap();

                                        let start_pos = Position::try_from(meta.start as usize)
                                            .unwrap_or(Position::MIN);
                                        let end_pos = Position::try_from(meta.end as usize)
                                            .unwrap_or(start_pos);

                                        let (ref_seq_id, _) = reference_sequence_names
                                            .insert_full(meta.chrom.as_bytes().into());

                                        let chunk = Chunk::new(start_vpos, end_vpos);
                                        let alignment_context = Some((ref_seq_id, start_pos, end_pos, true));
                                        indexer.add_record(alignment_context, chunk).ok();
                                    }

                                    // Write compressed block to S3
                                    uploader.write(&compressed)?;
                                    current_offset += compressed.len() as u64;
                                }

                                timing_stats_clone.bytes_compressed.fetch_add(
                                    total_uncompressed as u64,
                                    Ordering::Relaxed,
                                );
                            }
                            Ok(WriteMsg::Finish) => {
                                // Write EOF marker
                                uploader.write(BGZF_EOF)?;

                                // Finalize VCF upload
                                let bytes_uploaded = uploader.finalize()?;

                                // Build and upload CSI index
                                log::info!("Building CSI index...");
                                let reference_sequence_count = reference_sequence_names.len();

                                let final_header = Header::builder()
                                    .set_format(Format::Vcf)
                                    .set_reference_sequence_name_index(0)
                                    .set_start_position_index(1)
                                    .set_end_position_index(None)
                                    .set_line_comment_prefix(b'#')
                                    .set_line_skip_count(0)
                                    .set_reference_sequence_names(reference_sequence_names)
                                    .build();

                                let index = indexer
                                    .set_header(final_header)
                                    .build(reference_sequence_count);

                                // Write index to memory buffer
                                let mut index_buffer = Vec::new();
                                {
                                    let mut csi_writer = csi::io::Writer::new(&mut index_buffer);
                                    csi_writer.write_index(&index)
                                        .context("Failed to write CSI index")?;
                                }

                                // Upload index to S3
                                log::info!("Uploading CSI index ({} bytes) to {}", index_buffer.len(), index_uri_for_thread);
                                let index_rt = tokio::runtime::Builder::new_current_thread()
                                    .enable_all()
                                    .build()
                                    .context("Failed to create tokio runtime for index upload")?;

                                index_rt.block_on(async {
                                    let index_path = S3Path::parse(&index_uri_for_thread)?;
                                    let s3_uploader = S3Uploader::from_env().await?;
                                    s3_uploader.upload_bytes(index_buffer, &index_path).await
                                })?;

                                log::info!("CSI index uploaded to {}", index_uri_for_thread);
                                return Ok(CompressorResult::S3Uploaded(bytes_uploaded));
                            }
                            Err(_) => {
                                anyhow::bail!("Compression channel closed unexpectedly");
                            }
                        }
                    }
                })
            })
            .context("Failed to spawn compressor thread")?;

        let now = std::time::Instant::now();
        Ok(Self {
            sender: Some(tx),
            compressor_handle: Some(compressor_handle),
            buffer: Vec::with_capacity(BUFFER_SIZE),
            threads,
            bytes_written: 0,
            line_count: 0,
            output_mode: OutputMode::StreamingS3,
            start_time: now,
            chunks_sent: 0,
            last_progress_log: now,
            timing_stats,
            // Indexed mode enabled
            indexed_mode: true,
            current_block: Vec::with_capacity(BGZF_BLOCK_SIZE),
            current_block_records: Vec::with_capacity(64),
            pending_blocks: Vec::with_capacity(BATCH_SIZE_BLOCKS),
            index_s3_uri: Some(index_s3_uri),
        })
    }

    /// Flush the current buffer to the compressor thread.
    fn flush_buffer(&mut self) -> Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }

        // Take the current buffer and replace with a new one
        let data = std::mem::replace(&mut self.buffer, Vec::with_capacity(BUFFER_SIZE));

        // Measure time waiting to send (back-pressure from compressor)
        let send_start = std::time::Instant::now();

        // Send to compression thread
        if let Some(ref sender) = self.sender {
            sender
                .send(WriteMsg::Data(data))
                .context("Failed to send data to compression thread")?;
            self.chunks_sent += 1;

            // Record send wait time (back-pressure measurement)
            let send_wait = send_start.elapsed();
            self.timing_stats.send_wait_us.fetch_add(
                send_wait.as_micros() as u64,
                Ordering::Relaxed,
            );
        }

        // Log progress every 30 seconds
        let now = std::time::Instant::now();
        if now.duration_since(self.last_progress_log).as_secs() >= 30 {
            let elapsed = now.duration_since(self.start_time).as_secs_f64();
            let mb_written = self.bytes_written as f64 / (1024.0 * 1024.0);
            let throughput_mb = mb_written / elapsed;
            let variants_per_sec = self.line_count as f64 / elapsed;

            log::info!(
                "VCF write progress: {} variants, {:.1} MB uncompressed, {:.1} MB/s, {:.0} variants/s",
                self.line_count,
                mb_written,
                throughput_mb,
                variants_per_sec
            );
            self.last_progress_log = now;
        }

        Ok(())
    }

    /// Write the VCF header.
    pub fn write_header(&mut self, header: &str) -> Result<()> {
        let bytes = header.as_bytes();

        // Check if adding this would overflow the buffer
        if self.buffer.len() + bytes.len() > BUFFER_SIZE {
            self.flush_buffer()?;
        }

        self.buffer.extend_from_slice(bytes);
        self.bytes_written += bytes.len();
        Ok(())
    }

    /// Write raw bytes to the output (streaming).
    ///
    /// Data is buffered and sent to the compression thread when the buffer is full.
    pub fn write_bytes(&mut self, data: &[u8]) -> Result<()> {
        // Check if adding this data would overflow the buffer
        if self.buffer.len() + data.len() > BUFFER_SIZE {
            self.flush_buffer()?;
        }

        self.buffer.extend_from_slice(data);
        self.bytes_written += data.len();
        self.line_count += 1;

        Ok(())
    }

    /// Write a VCF line to the output (streaming).
    ///
    /// Data is buffered and sent to the compression thread when the buffer is full.
    pub fn write_line(&mut self, line: &str) -> Result<()> {
        self.write_bytes(line.as_bytes())
    }

    /// Write a VCF record with indexing metadata (indexed mode).
    ///
    /// This method is for indexed streaming mode. It tracks record positions
    /// for concurrent CSI index building. Records are accumulated into BGZF blocks,
    /// batched, and sent to the compressor thread.
    ///
    /// # Arguments
    /// * `chrom` - Chromosome/contig name
    /// * `pos` - Position (1-based)
    /// * `data` - Complete VCF line including newline
    pub fn write_record(&mut self, chrom: &str, pos: u64, data: &[u8]) -> Result<()> {
        if !self.indexed_mode {
            // Fall back to non-indexed write
            return self.write_bytes(data);
        }

        // Flush any buffered data (header) before writing indexed records
        // This ensures the header is written first
        if !self.buffer.is_empty() {
            self.flush_buffer()?;
        }

        // Check if we need to seal current block before adding this record
        let needs_new_block = self.current_block.len() + data.len() > BGZF_BLOCK_SIZE
            && !self.current_block.is_empty();

        if needs_new_block {
            self.seal_current_block()?;
        }

        // Record the start position in the (possibly new) current block
        let uoffset = self.current_block.len() as u16;
        self.current_block_records.push(RecordMeta {
            chrom: chrom.to_string(),
            start: pos,
            end: pos,
            uoffset,
        });

        // Write the data, potentially spanning multiple blocks
        let mut remaining = data;
        while !remaining.is_empty() {
            let space = BGZF_BLOCK_SIZE - self.current_block.len();
            let to_write = remaining.len().min(space);

            self.current_block.extend_from_slice(&remaining[..to_write]);
            remaining = &remaining[to_write..];

            // If we filled the block and have more data, seal it
            if self.current_block.len() >= BGZF_BLOCK_SIZE && !remaining.is_empty() {
                self.seal_current_block()?;
            }
        }

        self.bytes_written += data.len();
        self.line_count += 1;

        // Check if we should send a batch
        if self.pending_blocks.len() >= BATCH_SIZE_BLOCKS {
            self.flush_indexed_batch()?;
        }

        // Log progress periodically
        let now = std::time::Instant::now();
        if now.duration_since(self.last_progress_log).as_secs() >= 30 {
            let elapsed = now.duration_since(self.start_time).as_secs_f64();
            let mb_written = self.bytes_written as f64 / (1024.0 * 1024.0);
            let throughput_mb = mb_written / elapsed;
            let variants_per_sec = self.line_count as f64 / elapsed;

            log::info!(
                "Indexed VCF write progress: {} variants, {:.1} MB uncompressed, {:.1} MB/s, {:.0} variants/s",
                self.line_count,
                mb_written,
                throughput_mb,
                variants_per_sec
            );
            self.last_progress_log = now;
        }

        Ok(())
    }

    /// Seal the current BGZF block and add to pending blocks (indexed mode).
    fn seal_current_block(&mut self) -> Result<()> {
        if self.current_block.is_empty() {
            return Ok(());
        }

        let block = BlockWithMeta {
            data: std::mem::replace(&mut self.current_block, Vec::with_capacity(BGZF_BLOCK_SIZE)),
            records: std::mem::replace(&mut self.current_block_records, Vec::with_capacity(64)),
        };
        self.pending_blocks.push(block);

        Ok(())
    }

    /// Flush pending indexed blocks to the compressor thread.
    fn flush_indexed_batch(&mut self) -> Result<()> {
        if self.pending_blocks.is_empty() {
            return Ok(());
        }

        let blocks = std::mem::replace(&mut self.pending_blocks, Vec::with_capacity(BATCH_SIZE_BLOCKS));

        let send_start = std::time::Instant::now();
        if let Some(ref sender) = self.sender {
            sender.send(WriteMsg::IndexedBatch(blocks))
                .context("Failed to send indexed batch to compressor")?;
            self.chunks_sent += 1;

            self.timing_stats.send_wait_us.fetch_add(
                send_start.elapsed().as_micros() as u64,
                Ordering::Relaxed,
            );
        }

        Ok(())
    }

    /// Finalize compression and wait for completion.
    ///
    /// This method:
    /// 1. Flushes any remaining buffered data
    /// 2. Signals the compressor thread to finish
    /// 3. Waits for completion and returns the result
    fn finalize_and_wait(&mut self) -> Result<CompressorResult> {
        let total_elapsed = self.start_time.elapsed();
        let mb_written = self.bytes_written as f64 / (1024.0 * 1024.0);
        let throughput_mb = mb_written / total_elapsed.as_secs_f64();
        let variants_per_sec = self.line_count as f64 / total_elapsed.as_secs_f64();

        log::info!(
            "Finalizing VCF write: {} variants, {:.1} MB in {:.1}s ({:.1} MB/s, {:.0} variants/s)",
            self.line_count,
            mb_written,
            total_elapsed.as_secs_f64(),
            throughput_mb,
            variants_per_sec
        );

        // Flush any remaining data
        if self.indexed_mode {
            // Indexed mode: flush regular buffer first (contains header),
            // then seal current block and flush pending batch
            self.flush_buffer()?;
            self.seal_current_block()?;
            self.flush_indexed_batch()?;
        } else {
            // Non-indexed mode: flush buffer
            self.flush_buffer()?;
        }

        // Send finish signal
        if let Some(sender) = self.sender.take() {
            sender
                .send(WriteMsg::Finish)
                .context("Failed to send finish signal")?;
        }

        // Wait for compressor thread and get result
        let wait_start = std::time::Instant::now();
        let result = if let Some(handle) = self.compressor_handle.take() {
            match handle.join() {
                Ok(r) => r?,
                Err(e) => anyhow::bail!("Compressor thread panicked: {:?}", e),
            }
        } else {
            anyhow::bail!("No compressor handle");
        };
        let wait_time = wait_start.elapsed();

        if wait_time.as_millis() > 100 {
            log::info!(
                "Waited {:.1}s for compression/upload to complete",
                wait_time.as_secs_f64()
            );
        }

        // Log timing breakdown
        self.timing_stats.log_summary(total_elapsed);

        Ok(result)
    }

    /// Finalize the streaming S3 upload.
    ///
    /// For writers created with `new_streaming_s3()`, this waits for
    /// all data to be compressed and uploaded to S3.
    ///
    /// # Returns
    /// The total bytes uploaded to S3
    pub fn finalize_streaming_s3(&mut self) -> Result<u64> {
        match self.output_mode {
            OutputMode::StreamingS3 => {
                log::info!("Finalizing streaming S3 upload...");
                let result = self.finalize_and_wait()?;
                match result {
                    CompressorResult::S3Uploaded(bytes) => {
                        log::info!(
                            "Streaming S3 upload complete: {} bytes compressed from {} bytes ({:.1}% ratio)",
                            bytes,
                            self.bytes_written,
                            if self.bytes_written > 0 {
                                (bytes as f64 / self.bytes_written as f64) * 100.0
                            } else {
                                0.0
                            }
                        );
                        Ok(bytes)
                    }
                    CompressorResult::MemoryBuffer(_) => {
                        anyhow::bail!("Expected S3 upload result but got memory buffer")
                    }
                }
            }
            OutputMode::Memory => {
                anyhow::bail!("finalize_streaming_s3 called but writer is in memory mode")
            }
        }
    }

    /// Finalize and upload VCF data to S3.
    ///
    /// For writers created with `new()` (memory mode), this compresses
    /// all data in memory then uploads to S3.
    ///
    /// For writers created with `new_streaming_s3()`, call `finalize_streaming_s3()` instead.
    ///
    /// # Arguments
    /// * `s3_uri` - S3 URI in format s3://bucket/path/to/file.vcf.gz
    ///
    /// # Returns
    /// The size of the compressed data uploaded (in bytes)
    pub async fn finalize_to_s3(&mut self, s3_uri: &str) -> Result<u64> {
        match self.output_mode {
            OutputMode::Memory => {
                let s3_path = S3Path::parse(s3_uri)?;
                log::info!("Preparing S3 upload to {}", s3_uri);

                // Get compressed data from memory
                let result = self.finalize_and_wait()?;
                let compressed_data = match result {
                    CompressorResult::MemoryBuffer(data) => data,
                    CompressorResult::S3Uploaded(_) => {
                        anyhow::bail!("Expected memory buffer but got S3 upload result")
                    }
                };

                let size = compressed_data.len() as u64;
                log::info!(
                    "Compression complete: {} bytes -> {} bytes ({:.1}% ratio)",
                    self.bytes_written,
                    size,
                    if self.bytes_written > 0 {
                        (size as f64 / self.bytes_written as f64) * 100.0
                    } else {
                        0.0
                    }
                );

                // Upload to S3
                let uploader = S3Uploader::from_env().await?;
                uploader.upload_bytes(compressed_data, &s3_path).await?;

                log::info!(
                    "S3 upload complete: {} bytes ({} uncompressed) to {}",
                    size,
                    self.bytes_written,
                    s3_uri
                );

                Ok(size)
            }
            OutputMode::StreamingS3 => {
                // For streaming mode, data is already being uploaded
                // Just finalize and return the bytes uploaded
                self.finalize_streaming_s3()
            }
        }
    }

    /// Finalize and write compressed data to a local file.
    ///
    /// This is for writers created with `new()` (memory mode).
    pub fn finalize_to_file(&mut self, output_path: &PathBuf) -> Result<u64> {
        match self.output_mode {
            OutputMode::Memory => {
                log::info!("Writing compressed VCF to {:?}", output_path);

                let result = self.finalize_and_wait()?;
                let compressed_data = match result {
                    CompressorResult::MemoryBuffer(data) => data,
                    CompressorResult::S3Uploaded(_) => {
                        anyhow::bail!("Expected memory buffer but got S3 upload result")
                    }
                };

                let size = compressed_data.len() as u64;
                log::info!(
                    "Compression complete: {} bytes -> {} bytes ({:.1}% ratio)",
                    self.bytes_written,
                    size,
                    if self.bytes_written > 0 {
                        (size as f64 / self.bytes_written as f64) * 100.0
                    } else {
                        0.0
                    }
                );

                let file = File::create(output_path)
                    .context(format!("Failed to create output file: {:?}", output_path))?;
                let mut writer = BufWriter::new(file);
                writer.write_all(&compressed_data)?;
                writer.flush()?;

                log::info!(
                    "File write complete: {} bytes to {:?}",
                    size,
                    output_path
                );

                Ok(size)
            }
            OutputMode::StreamingS3 => {
                anyhow::bail!("finalize_to_file called but writer is in streaming S3 mode")
            }
        }
    }

    /// Get the total uncompressed bytes written.
    pub fn bytes_written(&self) -> usize {
        self.bytes_written
    }

    /// Get the number of lines written.
    pub fn line_count(&self) -> usize {
        self.line_count
    }

    /// Finalize and return the compressed data as bytes (for testing).
    ///
    /// Only works in memory mode. Panics if called in streaming S3 mode.
    #[cfg(test)]
    pub fn finalize_to_vec(&mut self) -> Result<Vec<u8>> {
        let result = self.finalize_and_wait()?;
        match result {
            CompressorResult::MemoryBuffer(data) => Ok(data),
            _ => anyhow::bail!("finalize_to_vec called but writer is not in memory mode"),
        }
    }
}

impl Drop for S3VcfWriter {
    fn drop(&mut self) {
        // Clean up if finalize wasn't called
        if self.sender.is_some() {
            log::warn!("S3VcfWriter dropped without calling finalize");
            // Drop the sender to signal the thread to stop
            self.sender.take();
        }
        if let Some(handle) = self.compressor_handle.take() {
            let _ = handle.join();
        }
    }
}

impl Drop for DoubleBufferVcfWriter {
    fn drop(&mut self) {
        // Clean up if finalize wasn't called
        if self.sender.is_some() {
            log::warn!("DoubleBufferVcfWriter dropped without calling finalize()");
            // Drop the sender to signal the thread to stop
            self.sender.take();
        }
        if let Some(handle) = self.writer_handle.take() {
            let _ = handle.join();
        }
    }
}

/// Builder for constructing VCF header with program information
pub struct VcfHeaderBuilder {
    lines: Vec<String>,
}

impl VcfHeaderBuilder {
    /// Create a new header builder from an existing header template
    pub fn new() -> Self {
        Self { lines: Vec::new() }
    }

    /// Add a raw header line
    pub fn add_line(&mut self, line: &str) -> &mut Self {
        self.lines.push(line.to_string());
        self
    }

    /// Add program version information
    pub fn add_program_info(&mut self, name: &str, version: &str, git_commit: Option<&str>) -> &mut Self {
        let commit_info = git_commit.map(|c| format!(",commit={}", c)).unwrap_or_default();
        self.lines.push(format!("##{}=<Version=\"{}\"{}>", name, version, commit_info));
        self
    }

    /// Add command line information
    pub fn add_command_line(&mut self, name: &str, args: &str) -> &mut Self {
        self.lines.push(format!("##{}_CommandLine=\"{}\"", name, args));
        self
    }

    /// Add INFO field definition
    pub fn add_info(&mut self, id: &str, number: &str, type_str: &str, description: &str) -> &mut Self {
        self.lines.push(format!(
            "##INFO=<ID={},Number={},Type={},Description=\"{}\">",
            id, number, type_str, description
        ));
        self
    }

    /// Build the header string
    pub fn build(&self) -> String {
        self.lines.join("\n") + "\n"
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::NamedTempFile;

    #[test]
    fn test_create_bgzf_block_small() {
        let data = b"Hello, BGZF!";
        let block = create_bgzf_block(data).unwrap();

        // Check header magic
        assert_eq!(&block[0..2], &[0x1f, 0x8b]);
        // Check BGZF subfield ID
        assert_eq!(&block[12..14], &[0x42, 0x43]);
    }

    #[test]
    fn test_create_bgzf_block_max_size() {
        // Test with maximum block size
        let data = vec![0u8; BGZF_BLOCK_SIZE];
        let block = create_bgzf_block(&data).unwrap();
        assert!(!block.is_empty());
    }

    #[test]
    fn test_split_into_blocks() {
        let data = vec![0u8; BGZF_BLOCK_SIZE * 2 + 100];
        let blocks = split_into_blocks(&data);
        assert_eq!(blocks.len(), 3);
        assert_eq!(blocks[0].len(), BGZF_BLOCK_SIZE);
        assert_eq!(blocks[1].len(), BGZF_BLOCK_SIZE);
        assert_eq!(blocks[2].len(), 100);
    }

    #[test]
    fn test_double_buffer_writer_basic() {
        let temp_file = NamedTempFile::new().unwrap();
        let path = temp_file.path().to_path_buf();

        let mut writer = DoubleBufferVcfWriter::new(&path, 2).unwrap();
        writer.write_header("##fileformat=VCFv4.2\n").unwrap();
        writer.write_line("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        writer.write_line("chr1\t100\t.\tA\tG\t30\tPASS\t.\n").unwrap();
        writer.finalize().unwrap();

        // Verify the file was created
        assert!(path.exists());
    }

    #[test]
    fn test_header_builder() {
        let mut builder = VcfHeaderBuilder::new();
        builder
            .add_line("##fileformat=VCFv4.2")
            .add_program_info("test_program", "1.0.0", Some("abc123"))
            .add_command_line("test_program", "--input test.vcf")
            .add_info("AN", "1", "Integer", "Total alleles");

        let header = builder.build();
        assert!(header.contains("##fileformat=VCFv4.2"));
        assert!(header.contains("test_program=<Version=\"1.0.0\",commit=abc123>"));
        assert!(header.contains("##INFO=<ID=AN"));
    }

    #[test]
    fn test_s3_vcf_writer_indexed_header_first() {
        // Test that header is written before variants in indexed mode
        // This is a regression test for the bug where header was missing in S3 output
        use std::io::Read;

        // Create writer in indexed mode using test-only constructor
        let mut writer = S3VcfWriter::new_indexed_memory(1);

        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        writer.write_header(header).unwrap();

        // Write some variants using write_record (indexed mode path)
        let variant1 = b"chr1\t100\t.\tA\tG\t30\tPASS\t.\n";
        let variant2 = b"chr1\t200\t.\tC\tT\t40\tPASS\t.\n";
        writer.write_record("chr1", 100, variant1).unwrap();
        writer.write_record("chr1", 200, variant2).unwrap();

        // Get compressed output
        let compressed = writer.finalize_to_vec().unwrap();

        // Decompress and verify header comes first
        let mut decoder = flate2::read::MultiGzDecoder::new(&compressed[..]);
        let mut content = String::new();
        decoder.read_to_string(&mut content).unwrap();

        // Header must start the file
        assert!(
            content.starts_with("##fileformat=VCFv4.2"),
            "VCF must start with header, got: {}",
            &content[..content.len().min(100)]
        );

        // Variants must come after header
        let header_end = content.find("#CHROM").unwrap();
        let first_variant = content.find("chr1\t100").unwrap();
        assert!(
            first_variant > header_end,
            "Variants must come after header line"
        );
    }

    #[test]
    fn test_s3_vcf_writer_indexed_no_variants() {
        // Test edge case: header only, no variants
        use std::io::Read;

        // Create writer in indexed mode using test-only constructor
        let mut writer = S3VcfWriter::new_indexed_memory(1);

        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        writer.write_header(header).unwrap();

        // No variants written - just finalize
        let compressed = writer.finalize_to_vec().unwrap();

        // Decompress and verify header is present
        let mut decoder = flate2::read::MultiGzDecoder::new(&compressed[..]);
        let mut content = String::new();
        decoder.read_to_string(&mut content).unwrap();

        assert!(
            content.starts_with("##fileformat=VCFv4.2"),
            "VCF must contain header even with no variants"
        );
        assert!(content.contains("#CHROM"), "VCF must contain #CHROM line");
    }

    #[test]
    fn test_s3_vcf_writer_non_indexed_header_first() {
        // Test that header is written before variants in non-indexed mode
        use std::io::Read;

        // Create writer in non-indexed mode (memory)
        let mut writer = S3VcfWriter::new(1);

        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        writer.write_header(header).unwrap();

        // Write variants using write_bytes (non-indexed mode path)
        writer.write_bytes(b"chr1\t100\t.\tA\tG\t30\tPASS\t.\n").unwrap();
        writer.write_bytes(b"chr1\t200\t.\tC\tT\t40\tPASS\t.\n").unwrap();

        // Get compressed output
        let compressed = writer.finalize_to_vec().unwrap();

        // Decompress and verify header comes first
        let mut decoder = flate2::read::MultiGzDecoder::new(&compressed[..]);
        let mut content = String::new();
        decoder.read_to_string(&mut content).unwrap();

        assert!(
            content.starts_with("##fileformat=VCFv4.2"),
            "VCF must start with header"
        );
    }
}
