//! Indexed BGZF writer - single-pass VCF writing with CSI index building.
//!
//! This module provides a high-performance VCF writer that builds the CSI (.csi) index
//! during the write pass, eliminating the need for a second pass to build the index.
//!
//! # Architecture
//!
//! ```text
//! Main Thread                          Compressor Thread
//! ───────────                          ─────────────────
//! write_record(chrom, pos, data)
//! accumulate into BGZF blocks
//! track (chrom, start, end, uoffset)
//! per block
//!         │
//!         ▼
//! batch ~60 blocks (4MB)               receive batch
//! with record metadata ─────────────►  compress blocks (parallel!)
//!         │                            write sequentially
//!         ▼                            track file offset
//! continue filling                     build index entries
//!                                              │
//!                                              ▼
//!                                      finalize() writes .csi
//! ```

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

/// BGZF block size: maximum uncompressed data per block (65280 bytes)
const BGZF_BLOCK_SIZE: usize = 65280;

/// Buffer size for batching blocks before sending to compressor (~4MB worth of blocks)
const BATCH_SIZE_BLOCKS: usize = 64;

/// BGZF EOF marker
const BGZF_EOF: &[u8] = &[
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Timing statistics for the indexed writer
#[derive(Default)]
pub struct IndexedWriterStats {
    pub send_wait_us: AtomicU64,
    pub compress_wait_us: AtomicU64,
    pub compress_time_us: AtomicU64,
    pub index_time_us: AtomicU64,
    pub bytes_compressed: AtomicU64,
    pub records_indexed: AtomicU64,
}

impl IndexedWriterStats {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn log_summary(&self, total_duration: std::time::Duration) {
        let send_wait = self.send_wait_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let compress_wait = self.compress_wait_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let compress_time = self.compress_time_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let index_time = self.index_time_us.load(Ordering::Relaxed) as f64 / 1_000_000.0;
        let bytes = self.bytes_compressed.load(Ordering::Relaxed);
        let records = self.records_indexed.load(Ordering::Relaxed);
        let total = total_duration.as_secs_f64();

        let compress_throughput = if compress_time > 0.0 {
            bytes as f64 / (1024.0 * 1024.0) / compress_time
        } else {
            0.0
        };

        log::info!("Indexed BGZF Writer Timing:");
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!(
            "  Main thread send wait     {:>7.2}s  ({:>5.1}%)",
            send_wait,
            send_wait / total * 100.0
        );
        log::info!(
            "  Compressor wait for data  {:>7.2}s  ({:>5.1}%)",
            compress_wait,
            compress_wait / total * 100.0
        );
        log::info!(
            "  Compression time          {:>7.2}s  ({:>5.1}%)  [{:.1} MB/s]",
            compress_time,
            compress_time / total * 100.0,
            compress_throughput
        );
        log::info!(
            "  Index building time       {:>7.2}s  ({:>5.1}%)  [{} records]",
            index_time,
            index_time / total * 100.0,
            records
        );
        log::info!("────────────────────────────────────────────────────────────────");
    }
}

/// Record metadata for index building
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

/// A BGZF block with its associated record metadata
struct BlockWithMeta {
    /// Uncompressed block data
    data: Vec<u8>,
    /// Records in this block
    records: Vec<RecordMeta>,
}

/// Message type for communication with compressor thread
enum WriteMsg {
    /// Batch of blocks to compress and index
    Batch(Vec<BlockWithMeta>),
    /// Signal to finish and write index
    Finish,
}

/// Create a BGZF block from uncompressed data using ISA-L compression.
fn create_bgzf_block(data: &[u8]) -> Result<Vec<u8>> {
    let mut compressed_buf = vec![0u8; data.len() + 128];
    let compressed_len = compress_into(data, &mut compressed_buf, CompressionLevel::Three, Codec::Deflate)
        .context("ISA-L compression failed")?;
    compressed_buf.truncate(compressed_len);

    let block_size = 18 + compressed_buf.len() + 8;
    if block_size > 65536 {
        anyhow::bail!("BGZF block too large: {} bytes", block_size);
    }
    let bsize = (block_size - 1) as u16;

    let mut block = Vec::with_capacity(block_size);

    // BGZF header (18 bytes)
    block.extend_from_slice(&[
        0x1f, 0x8b, // gzip magic
        0x08,       // compression method (deflate)
        0x04,       // flags (FEXTRA)
        0x00, 0x00, 0x00, 0x00, // mtime
        0x00,       // extra flags
        0xff,       // OS
        0x06, 0x00, // extra field length
        0x42, 0x43, // BGZF subfield ID
        0x02, 0x00, // subfield length
    ]);
    block.push((bsize & 0xff) as u8);
    block.push(((bsize >> 8) & 0xff) as u8);

    // Compressed data
    block.extend_from_slice(&compressed_buf);

    // CRC32 and ISIZE trailer
    let crc = crc32fast::hash(data);
    block.extend_from_slice(&crc.to_le_bytes());
    block.extend_from_slice(&(data.len() as u32).to_le_bytes());

    Ok(block)
}

/// High-performance indexed BGZF VCF writer.
///
/// Builds a CSI index during the write pass, eliminating the need for
/// a second pass to build the index after writing.
pub struct IndexedBgzfWriter {
    /// Channel sender for block batches
    sender: Option<Sender<WriteMsg>>,
    /// Compressor thread handle
    compressor_handle: Option<JoinHandle<Result<()>>>,
    /// Current block being filled
    current_block: Vec<u8>,
    /// Record metadata for current block
    current_block_records: Vec<RecordMeta>,
    /// Pending blocks waiting to be sent as a batch
    pending_blocks: Vec<BlockWithMeta>,
    /// Output VCF path
    output_path: PathBuf,
    /// Total bytes written (uncompressed)
    bytes_written: usize,
    /// Total records written
    records_written: usize,
    /// Start time
    start_time: std::time::Instant,
    /// Timing statistics
    stats: Arc<IndexedWriterStats>,
}

impl IndexedBgzfWriter {
    /// Create a new indexed BGZF writer.
    ///
    /// # Arguments
    /// * `output_path` - Path to the output .vcf.gz file
    /// * `threads` - Number of compression threads (0 = auto-detect)
    pub fn new(output_path: &PathBuf, threads: usize) -> Result<Self> {
        let threads = if threads == 0 { num_cpus::get() } else { threads };

        log::info!(
            "Initializing IndexedBgzfWriter for {:?} with {} compression thread(s)",
            output_path,
            threads
        );

        let stats = IndexedWriterStats::new();
        let stats_clone = Arc::clone(&stats);

        let (tx, rx): (Sender<WriteMsg>, Receiver<WriteMsg>) = bounded(2);

        let output_path_clone = output_path.clone();

        let compressor_handle = thread::Builder::new()
            .name("indexed-bgzf-writer".into())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || -> Result<()> {
                // Create output file
                let file = File::create(&output_path_clone)
                    .context(format!("Failed to create output file: {:?}", output_path_clone))?;
                let mut writer = BufWriter::with_capacity(1024 * 1024, file);

                // Initialize CSI indexer with VCF format
                // CSI uses min_shift=14 and depth=5 by default (same as tabix)
                let mut indexer = Indexer::<BinnedIndex>::default();
                // Track chromosome names to IDs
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
                        stats_clone.compress_wait_us.fetch_add(
                            wait_start.elapsed().as_micros() as u64,
                            Ordering::Relaxed,
                        );

                        match msg {
                            Ok(WriteMsg::Batch(blocks)) => {
                                let total_uncompressed: usize = blocks.iter().map(|b| b.data.len()).sum();

                                // Compress blocks in parallel
                                let compress_start = std::time::Instant::now();
                                let compressed_blocks: Vec<(Vec<u8>, Vec<RecordMeta>)> = blocks
                                    .into_par_iter()
                                    .map(|block| {
                                        let compressed = create_bgzf_block(&block.data).unwrap();
                                        (compressed, block.records)
                                    })
                                    .collect();
                                stats_clone.compress_time_us.fetch_add(
                                    compress_start.elapsed().as_micros() as u64,
                                    Ordering::Relaxed,
                                );

                                // Write blocks sequentially and build index
                                let index_start = std::time::Instant::now();
                                for (compressed, records) in compressed_blocks {
                                    // Add records to index with correct virtual positions
                                    for meta in &records {
                                        let start_vpos = bgzf::VirtualPosition::try_from(
                                            (current_offset << 16) | (meta.uoffset as u64)
                                        ).unwrap();
                                        // End virtual position is start of next potential record
                                        // For simplicity, use same block end
                                        let end_vpos = bgzf::VirtualPosition::try_from(
                                            (current_offset << 16) | (meta.uoffset as u64 + 1)
                                        ).unwrap();

                                        let start_pos = Position::try_from(meta.start as usize)
                                            .unwrap_or(Position::MIN);
                                        let end_pos = Position::try_from(meta.end as usize)
                                            .unwrap_or(start_pos);

                                        // Get or insert reference sequence ID
                                        let (ref_seq_id, _) = reference_sequence_names
                                            .insert_full(meta.chrom.as_bytes().into());

                                        let chunk = Chunk::new(start_vpos, end_vpos);
                                        // CSI add_record takes (ref_seq_id, start, end, is_mapped)
                                        let alignment_context = Some((ref_seq_id, start_pos, end_pos, true));
                                        indexer.add_record(alignment_context, chunk)
                                            .ok(); // Ignore errors for now
                                    }
                                    stats_clone.records_indexed.fetch_add(
                                        records.len() as u64,
                                        Ordering::Relaxed,
                                    );

                                    // Write compressed block
                                    writer.write_all(&compressed)?;
                                    current_offset += compressed.len() as u64;
                                }
                                stats_clone.index_time_us.fetch_add(
                                    index_start.elapsed().as_micros() as u64,
                                    Ordering::Relaxed,
                                );
                                stats_clone.bytes_compressed.fetch_add(
                                    total_uncompressed as u64,
                                    Ordering::Relaxed,
                                );
                            }
                            Ok(WriteMsg::Finish) => {
                                // Write BGZF EOF marker
                                writer.write_all(BGZF_EOF)?;
                                writer.flush()?;
                                drop(writer);

                                // Build CSI index with header containing reference sequence names
                                log::info!("Building CSI index...");
                                let reference_sequence_count = reference_sequence_names.len();

                                // Update header with reference sequence names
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

                                let csi_path = PathBuf::from(format!("{}.csi", output_path_clone.display()));
                                let csi_file = File::create(&csi_path)
                                    .context(format!("Failed to create index file: {:?}", csi_path))?;
                                let mut csi_writer = csi::io::Writer::new(csi_file);
                                csi_writer.write_index(&index)
                                    .context("Failed to write CSI index")?;

                                log::info!("CSI index written to {:?}", csi_path);
                                break;
                            }
                            Err(_) => break,
                        }
                    }
                    Ok(())
                })
            })
            .context("Failed to spawn compressor thread")?;

        Ok(Self {
            sender: Some(tx),
            compressor_handle: Some(compressor_handle),
            current_block: Vec::with_capacity(BGZF_BLOCK_SIZE),
            current_block_records: Vec::with_capacity(64),
            pending_blocks: Vec::with_capacity(BATCH_SIZE_BLOCKS),
            output_path: output_path.clone(),
            bytes_written: 0,
            records_written: 0,
            start_time: std::time::Instant::now(),
            stats,
        })
    }

    /// Write the VCF header.
    ///
    /// The header is written as regular data (not indexed).
    pub fn write_header(&mut self, header: &str) -> Result<()> {
        let bytes = header.as_bytes();

        // Headers can be large, handle spanning multiple blocks
        let mut remaining = bytes;
        while !remaining.is_empty() {
            let space = BGZF_BLOCK_SIZE - self.current_block.len();
            let to_write = remaining.len().min(space);

            self.current_block.extend_from_slice(&remaining[..to_write]);
            self.bytes_written += to_write;
            remaining = &remaining[to_write..];

            if self.current_block.len() >= BGZF_BLOCK_SIZE {
                self.seal_current_block()?;
            }
        }

        Ok(())
    }

    /// Write a VCF record with indexing metadata.
    ///
    /// Handles records of any size, including those larger than a BGZF block.
    /// For large records, the index points to the start of the record in its first block.
    ///
    /// # Arguments
    /// * `chrom` - Chromosome/contig name
    /// * `pos` - Position (1-based)
    /// * `data` - Complete VCF line including newline
    pub fn write_record(&mut self, chrom: &str, pos: u64, data: &[u8]) -> Result<()> {
        // Track record position - the index entry points to where the record STARTS
        // This is captured BEFORE we potentially seal and start a new block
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
        self.records_written += 1;

        // Check if we should send a batch
        if self.pending_blocks.len() >= BATCH_SIZE_BLOCKS {
            self.flush_batch()?;
        }

        Ok(())
    }

    /// Seal the current block and add to pending blocks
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

    /// Flush pending blocks to the compressor thread
    fn flush_batch(&mut self) -> Result<()> {
        if self.pending_blocks.is_empty() {
            return Ok(());
        }

        let blocks = std::mem::replace(&mut self.pending_blocks, Vec::with_capacity(BATCH_SIZE_BLOCKS));

        let send_start = std::time::Instant::now();
        if let Some(ref sender) = self.sender {
            sender.send(WriteMsg::Batch(blocks))
                .context("Failed to send batch to compressor")?;
            self.stats.send_wait_us.fetch_add(
                send_start.elapsed().as_micros() as u64,
                Ordering::Relaxed,
            );
        }

        Ok(())
    }

    /// Finalize the output, building and writing the CSI index.
    pub fn finalize(mut self) -> Result<()> {
        let total_elapsed = self.start_time.elapsed();

        log::info!(
            "Finalizing indexed VCF: {} records, {} bytes in {:.1}s",
            self.records_written,
            self.bytes_written,
            total_elapsed.as_secs_f64()
        );

        // Seal any remaining data in current block
        self.seal_current_block()?;

        // Flush any pending blocks
        self.flush_batch()?;

        // Send finish signal
        if let Some(sender) = self.sender.take() {
            sender.send(WriteMsg::Finish)
                .context("Failed to send finish signal")?;
        }

        // Wait for compressor thread
        if let Some(handle) = self.compressor_handle.take() {
            match handle.join() {
                Ok(result) => result?,
                Err(e) => anyhow::bail!("Compressor thread panicked: {:?}", e),
            }
        }

        self.stats.log_summary(total_elapsed);

        log::info!("Indexed VCF output complete: {:?}", self.output_path);
        Ok(())
    }

    /// Get the number of records written.
    pub fn records_written(&self) -> usize {
        self.records_written
    }

    /// Get the total bytes written (uncompressed).
    pub fn bytes_written(&self) -> usize {
        self.bytes_written
    }
}

impl Drop for IndexedBgzfWriter {
    fn drop(&mut self) {
        if self.sender.is_some() {
            log::warn!("IndexedBgzfWriter dropped without calling finalize()");
            self.sender.take();
        }
        if let Some(handle) = self.compressor_handle.take() {
            let _ = handle.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::NamedTempFile;

    #[test]
    fn test_indexed_writer_basic() {
        let temp_file = NamedTempFile::new().unwrap();
        let path = temp_file.path().to_path_buf();

        let mut writer = IndexedBgzfWriter::new(&path, 2).unwrap();
        writer.write_header("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        writer.write_record("chr1", 100, b"chr1\t100\t.\tA\tG\t30\tPASS\t.\n").unwrap();
        writer.write_record("chr1", 200, b"chr1\t200\t.\tC\tT\t40\tPASS\t.\n").unwrap();
        writer.finalize().unwrap();

        // Verify files exist
        assert!(path.exists());
        let csi_path = PathBuf::from(format!("{}.csi", path.display()));
        assert!(csi_path.exists());
    }
}
