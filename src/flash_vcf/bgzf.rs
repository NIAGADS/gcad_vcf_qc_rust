//! BGZF (Blocked GNU Zip Format) reader using ISA-L for fast decompression.
//!
//! BGZF is a block-based gzip format used by BAM/VCF files. Each block is:
//! - Independent gzip stream (can be decompressed in parallel)
//! - Maximum 64KB uncompressed data
//! - Contains BSIZE field in gzip extra data indicating block size
//!
//! This implementation uses Intel's ISA-L for ~5-10x faster decompression than zlib.

use anyhow::{bail, Context, Result};
#[cfg(test)]
use memchr::arch::all::memchr::One;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;
#[cfg(test)]
use std::sync::LazyLock;
use std::time::{Duration, Instant};

/// Pre-built newline finder for line parsing
#[cfg(test)]
static NEWLINE_FINDER: LazyLock<One> = LazyLock::new(|| One::new(b'\n'));

/// BGZF magic bytes: standard gzip header with BGZF extra field
const BGZF_MAGIC: [u8; 4] = [0x1f, 0x8b, 0x08, 0x04];

/// Maximum size of a BGZF block (64KB uncompressed)
const BGZF_MAX_BLOCK_SIZE: usize = 65536;

/// Size of BGZF block header (fixed)
const BGZF_HEADER_SIZE: usize = 18;

/// BGZF EOF marker block
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff,
    0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Detailed timing breakdown for BGZF decompression operations
#[derive(Debug, Clone, Default)]
pub struct BgzfTiming {
    /// Time spent waiting on file I/O (reading compressed data from disk)
    pub io_wait_time: Duration,
    /// Time spent in ISA-L decompression (CPU work)
    pub decompress_time: Duration,
    /// Number of BGZF blocks processed
    pub blocks_processed: u64,
    /// Total compressed bytes read from disk
    pub compressed_bytes: u64,
    /// Total decompressed bytes produced
    pub decompressed_bytes: u64,
}

impl BgzfTiming {
    /// Print a summary of BGZF timing to log
    pub fn print_summary(&self) {
        let total = self.io_wait_time + self.decompress_time;
        if total.as_nanos() == 0 {
            return;
        }

        let io_pct = self.io_wait_time.as_secs_f64() / total.as_secs_f64() * 100.0;
        let decomp_pct = self.decompress_time.as_secs_f64() / total.as_secs_f64() * 100.0;

        let compressed_mb = self.compressed_bytes as f64 / (1024.0 * 1024.0);
        let decompressed_mb = self.decompressed_bytes as f64 / (1024.0 * 1024.0);

        let io_throughput = if self.io_wait_time.as_secs_f64() > 0.0 {
            compressed_mb / self.io_wait_time.as_secs_f64()
        } else {
            0.0
        };

        let decomp_throughput = if self.decompress_time.as_secs_f64() > 0.0 {
            decompressed_mb / self.decompress_time.as_secs_f64()
        } else {
            0.0
        };

        log::info!("BGZF Timing Breakdown:");
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!("  File I/O Wait         {:>10.3}s  ({:>5.1}%)  [{:.1} MB @ {:.0} MB/s]",
            self.io_wait_time.as_secs_f64(), io_pct, compressed_mb, io_throughput);
        log::info!("  ISA-L Decompress      {:>10.3}s  ({:>5.1}%)  [{:.1} MB @ {:.0} MB/s]",
            self.decompress_time.as_secs_f64(), decomp_pct, decompressed_mb, decomp_throughput);
        log::info!("────────────────────────────────────────────────────────────────");
        log::info!("  Total (BGZF)          {:>10.3}s  [{} blocks, {:.1}x compression]",
            total.as_secs_f64(), self.blocks_processed,
            if self.compressed_bytes > 0 { decompressed_mb / compressed_mb } else { 0.0 });
    }
}

/// BGZF block reader using ISA-L for decompression
pub struct BgzfReader {
    file: BufReader<File>,
    /// Current file position (compressed bytes)
    file_pos: u64,
    /// Compressed offset of the block held in `decompressed_buf`
    block_offset: u64,
    /// Total file size
    file_size: u64,
    /// Buffer for reading compressed blocks
    compressed_buf: Vec<u8>,
    /// Buffer for decompressed data
    decompressed_buf: Vec<u8>,
    /// Current position in decompressed buffer
    decompressed_pos: usize,
    /// Valid bytes in decompressed buffer
    decompressed_len: usize,
    /// ISA-L inflate state
    inflate_state: isal::read::Decoder<std::io::Cursor<Vec<u8>>>,
    /// Detailed timing breakdown
    timing: BgzfTiming,
}

impl BgzfReader {
    /// Open a BGZF-compressed file
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path.as_ref())
            .with_context(|| format!("Failed to open {:?}", path.as_ref()))?;
        let file_size = file.metadata()?.len();
        let file = BufReader::with_capacity(256 * 1024, file); // 256KB read buffer

        // Create a dummy decoder - we'll recreate it for each block
        let dummy_cursor = std::io::Cursor::new(Vec::new());
        let inflate_state = isal::read::Decoder::new(dummy_cursor, isal::Codec::Gzip);

        Ok(Self {
            file,
            file_pos: 0,
            block_offset: 0,
            file_size,
            compressed_buf: vec![0u8; BGZF_MAX_BLOCK_SIZE + 1024],
            decompressed_buf: vec![0u8; BGZF_MAX_BLOCK_SIZE],
            decompressed_pos: 0,
            decompressed_len: 0,
            inflate_state,
            timing: BgzfTiming::default(),
        })
    }

    /// Get the detailed timing breakdown for this reader
    pub fn timing(&self) -> &BgzfTiming {
        &self.timing
    }

    /// Seek to a specific compressed byte offset
    pub fn seek(&mut self, offset: u64) -> Result<()> {
        self.file.seek(SeekFrom::Start(offset))?;
        self.file_pos = offset;
        self.decompressed_pos = 0;
        self.decompressed_len = 0;
        Ok(())
    }

    /// Seek to a BGZF virtual position.
    ///
    /// A virtual position encodes both the compressed block offset (high 48 bits)
    /// and the uncompressed offset within the block (low 16 bits).
    ///
    /// # Arguments
    /// * `vpos` - Virtual position (compressed_offset << 16 | uncompressed_offset)
    ///
    /// # Returns
    /// * `Ok(())` on success
    /// * `Err(_)` if seeking or decompression fails
    pub fn seek_to_virtual_position(&mut self, vpos: u64) -> Result<()> {
        let compressed_offset = vpos >> 16;
        let uncompressed_offset = (vpos & 0xFFFF) as usize;

        log::debug!(
            "Seeking to virtual position: compressed={}, uncompressed={}",
            compressed_offset,
            uncompressed_offset
        );

        // Seek to the compressed block
        self.file.seek(SeekFrom::Start(compressed_offset))?;
        self.file_pos = compressed_offset;
        self.decompressed_pos = 0;
        self.decompressed_len = 0;

        // Read and decompress the block at this position
        if !self.read_block()? {
            // EOF reached - this is valid if the region is at the very end
            log::debug!("EOF reached during seek to virtual position");
            return Ok(());
        }

        // Position within the decompressed block
        if uncompressed_offset > self.decompressed_len {
            bail!(
                "Virtual position uncompressed offset {} exceeds block size {}",
                uncompressed_offset,
                self.decompressed_len
            );
        }

        self.decompressed_pos = uncompressed_offset;

        log::debug!(
            "Seeked to virtual position: now at compressed_pos={}, decompressed_pos={}/{}",
            self.file_pos,
            self.decompressed_pos,
            self.decompressed_len
        );

        Ok(())
    }

    /// The virtual position of the next unread byte. At the end of a block this is the block's
    /// end; after [`fill_buf`](Self::fill_buf) it is the next block's start.
    pub fn virtual_position(&self) -> u64 {
        (self.block_offset << 16) | (self.decompressed_pos as u64)
    }

    /// The unread bytes of the current block, reading the next block first when this one is used
    /// up. Empty at the end of the file.
    pub fn fill_buf(&mut self) -> Result<&[u8]> {
        while self.decompressed_pos >= self.decompressed_len {
            if !self.read_block()? {
                return Ok(&[]);
            }
        }
        Ok(&self.decompressed_buf[self.decompressed_pos..self.decompressed_len])
    }

    /// Mark `n` bytes returned by [`fill_buf`](Self::fill_buf) as read.
    pub fn consume(&mut self, n: usize) {
        self.decompressed_pos = (self.decompressed_pos + n).min(self.decompressed_len);
    }

    /// Get current file position
    pub fn position(&self) -> u64 {
        self.file_pos
    }

    /// Check if at end of file
    pub fn is_eof(&self) -> bool {
        self.file_pos >= self.file_size && self.decompressed_pos >= self.decompressed_len
    }

    /// Read and decompress the next BGZF block
    fn read_block(&mut self) -> Result<bool> {
        // ===== I/O PHASE: Read header =====
        let io_start = Instant::now();
        let block_offset = self.file_pos;

        // Read minimal header (12 bytes: 10-byte gzip header + 2-byte XLEN)
        let mut header = [0u8; 12];
        match self.file.read_exact(&mut header) {
            Ok(_) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
                return Ok(false); // EOF
            }
            Err(e) => return Err(e.into()),
        }

        // Validate BGZF magic
        if header[0..4] != BGZF_MAGIC {
            bail!("Invalid BGZF magic at offset {}", self.file_pos);
        }

        // Extract XLEN (extra field length) at offset 10-11 (little-endian)
        let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;

        // Read extra field
        let mut extra = vec![0u8; xlen];
        self.file.read_exact(&mut extra)?;

        // Find BSIZE in extra field (BC subfield)
        let bsize = Self::find_bsize(&extra)?;

        // Total block size = BSIZE + 1 (BSIZE is size minus 1)
        let block_size = bsize as usize + 1;

        // Validate block size
        if block_size > BGZF_MAX_BLOCK_SIZE + 1024 {
            bail!("BGZF block too large: {} bytes", block_size);
        }

        // Calculate remaining bytes to read (block_size - 12-byte header - extra field)
        let remaining = block_size - 12 - xlen;

        // Read the rest of the block (compressed data + trailer)
        self.compressed_buf.resize(remaining, 0);
        self.file.read_exact(&mut self.compressed_buf[..remaining])?;

        // Record I/O time and bytes
        self.timing.io_wait_time += io_start.elapsed();
        self.timing.compressed_bytes += block_size as u64;

        // Update file position
        self.file_pos += block_size as u64;

        // Check for EOF block
        if block_size == 28 && remaining == 10 {
            // This might be the EOF marker
            let isize = u32::from_le_bytes([
                self.compressed_buf[remaining - 4],
                self.compressed_buf[remaining - 3],
                self.compressed_buf[remaining - 2],
                self.compressed_buf[remaining - 1],
            ]);
            if isize == 0 {
                return Ok(false); // EOF
            }
        }

        // ===== DECOMPRESSION PHASE =====
        let decompress_start = Instant::now();

        // Decompress using ISA-L
        // The compressed data starts after the header+extra, and excludes the 8-byte trailer
        let compressed_data_len = remaining - 8; // Exclude CRC32 (4 bytes) + ISIZE (4 bytes)

        // Get ISIZE (uncompressed size) from trailer
        let isize = u32::from_le_bytes([
            self.compressed_buf[remaining - 4],
            self.compressed_buf[remaining - 3],
            self.compressed_buf[remaining - 2],
            self.compressed_buf[remaining - 1],
        ]) as usize;

        if isize > BGZF_MAX_BLOCK_SIZE {
            bail!("BGZF uncompressed size too large: {} bytes", isize);
        }

        // Decompress the block
        self.decompressed_buf.resize(isize, 0);

        // Use ISA-L to decompress raw deflate data
        // The compressed data is raw DEFLATE (no gzip header/trailer)
        let cursor = std::io::Cursor::new(self.compressed_buf[..compressed_data_len].to_vec());
        let mut decoder = isal::read::Decoder::new(cursor, isal::Codec::Deflate);

        let mut total_read = 0;
        loop {
            match decoder.read(&mut self.decompressed_buf[total_read..isize]) {
                Ok(0) => break,
                Ok(n) => total_read += n,
                Err(e) => bail!("ISA-L decompression error: {}", e),
            }
        }

        // Record decompression time and stats
        self.timing.decompress_time += decompress_start.elapsed();
        self.timing.decompressed_bytes += total_read as u64;
        self.timing.blocks_processed += 1;

        self.decompressed_len = total_read;
        self.decompressed_pos = 0;
        self.block_offset = block_offset;

        Ok(true)
    }

    /// Find BSIZE in BGZF extra field
    fn find_bsize(extra: &[u8]) -> Result<u16> {
        let mut pos = 0;
        while pos + 4 <= extra.len() {
            let si1 = extra[pos];
            let si2 = extra[pos + 1];
            let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;

            if si1 == 66 && si2 == 67 && slen == 2 {
                // Found BC subfield
                if pos + 6 > extra.len() {
                    bail!("Truncated BC subfield");
                }
                return Ok(u16::from_le_bytes([extra[pos + 4], extra[pos + 5]]));
            }

            pos += 4 + slen;
        }
        bail!("BSIZE not found in BGZF extra field");
    }

    /// Read bytes from the decompressed stream
    pub fn read(&mut self, buf: &mut [u8]) -> Result<usize> {
        let mut total_read = 0;

        while total_read < buf.len() {
            // If buffer exhausted, read next block
            if self.decompressed_pos >= self.decompressed_len {
                if !self.read_block()? {
                    break; // EOF
                }
            }

            // Copy from decompressed buffer
            let available = self.decompressed_len - self.decompressed_pos;
            let to_copy = std::cmp::min(available, buf.len() - total_read);
            buf[total_read..total_read + to_copy]
                .copy_from_slice(&self.decompressed_buf[self.decompressed_pos..self.decompressed_pos + to_copy]);
            self.decompressed_pos += to_copy;
            total_read += to_copy;
        }

        Ok(total_read)
    }

    /// Replace the contents of `line` with the next line (without its `\n`), copied straight
    /// from the decompressed blocks. Returns false at the end of the data; a last line
    /// without `\n` is still returned. Gives the lines [`LineBuffer::read_line`] gives.
    pub fn read_line_into(&mut self, line: &mut Vec<u8>) -> Result<bool> {
        line.clear();
        let mut any = false;
        loop {
            let available = self.fill_buf()?;
            if available.is_empty() {
                return Ok(any);
            }
            any = true;
            match memchr::memchr(b'\n', available) {
                Some(i) => {
                    line.extend_from_slice(&available[..i]);
                    self.consume(i + 1);
                    return Ok(true);
                }
                None => {
                    let n = available.len();
                    line.extend_from_slice(available);
                    self.consume(n);
                }
            }
        }
    }
}

/// Line buffer that handles VCF lines spanning multiple BGZF blocks.
///
/// With 100k samples, a single VCF line can be ~1.5MB, spanning ~24 blocks. The readers use
/// [`BgzfReader::read_line_into`]; this stays as the reference its tests compare against.
#[cfg(test)]
pub struct LineBuffer {
    buffer: Vec<u8>,
    /// Start of unconsumed data
    start: usize,
    /// End of valid data
    end: usize,
}

#[cfg(test)]
impl LineBuffer {
    /// Create a new line buffer with default capacity
    pub fn new() -> Self {
        Self::with_capacity(2 * 1024 * 1024) // 2MB initial capacity
    }

    /// Create a new line buffer with specified capacity
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            buffer: vec![0u8; capacity],
            start: 0,
            end: 0,
        }
    }

    /// Read the next line from the BGZF reader.
    /// Returns None at EOF.
    pub fn read_line<'a>(&'a mut self, reader: &mut BgzfReader) -> Result<Option<&'a [u8]>> {
        loop {
            // Search for newline in current buffer using pre-built finder
            if let Some(newline_pos) = NEWLINE_FINDER.find(&self.buffer[self.start..self.end]) {
                let line_end = self.start + newline_pos;
                let line = &self.buffer[self.start..line_end];
                self.start = line_end + 1; // Skip the newline
                return Ok(Some(line));
            }

            // No newline found - need to read more data

            // Compact buffer if needed
            if self.start > 0 {
                self.buffer.copy_within(self.start..self.end, 0);
                self.end -= self.start;
                self.start = 0;
            }

            // Grow buffer if full
            if self.end >= self.buffer.len() {
                self.buffer.resize(self.buffer.len() * 2, 0);
            }

            // Read more data
            let bytes_read = reader.read(&mut self.buffer[self.end..])?;
            if bytes_read == 0 {
                // EOF - return remaining data as last line if any
                if self.end > self.start {
                    let line = &self.buffer[self.start..self.end];
                    self.start = self.end;
                    return Ok(Some(line));
                }
                return Ok(None);
            }
            self.end += bytes_read;
        }
    }

    /// Reset the buffer
    pub fn reset(&mut self) {
        self.start = 0;
        self.end = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_find_bsize() {
        // Standard BGZF extra field: SI1=66 ('B'), SI2=67 ('C'), SLEN=2, BSIZE=value
        let extra = [66, 67, 2, 0, 0x1b, 0x00]; // BSIZE = 27
        assert_eq!(BgzfReader::find_bsize(&extra).unwrap(), 27);
    }

    fn write_bgzf(dir: &tempfile::TempDir, name: &str, data: &[u8]) -> std::path::PathBuf {
        use std::io::Write;
        let path = dir.path().join(name);
        let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&path).unwrap());
        writer.write_all(data).unwrap();
        writer.finish().unwrap();
        path
    }

    fn lines_by_line_buffer(path: &std::path::Path) -> Vec<Vec<u8>> {
        let mut bgzf = BgzfReader::new(path).unwrap();
        let mut buffer = LineBuffer::new();
        let mut lines = Vec::new();
        while let Some(line) = buffer.read_line(&mut bgzf).unwrap() {
            lines.push(line.to_vec());
        }
        lines
    }

    fn lines_by_read_line_into(path: &std::path::Path) -> Vec<Vec<u8>> {
        let mut bgzf = BgzfReader::new(path).unwrap();
        let mut line = Vec::new();
        let mut lines = Vec::new();
        while bgzf.read_line_into(&mut line).unwrap() {
            lines.push(line.clone());
        }
        lines
    }

    #[test]
    fn read_line_into_gives_the_lines_of_line_buffer() {
        let long: Vec<u8> = (0..300_000u32).map(|i| b"0123456789:./\t"[(i % 14) as usize]).collect();
        let mut data = b"#header\nchr1\t1\n\nwith cr\r\n".to_vec();
        data.extend_from_slice(&long);
        data.extend_from_slice(b"\nshort\n");
        data.extend_from_slice(&long);
        data.extend_from_slice(b"\nlast line without newline");
        let dir = tempfile::tempdir().unwrap();
        for (name, data) in [
            ("no_final_newline.gz", data.clone()),
            ("final_newline.gz", [data.as_slice(), b"\n"].concat()),
            ("empty.gz", Vec::new()),
            ("only_newline.gz", b"\n".to_vec()),
        ] {
            let path = write_bgzf(&dir, name, &data);
            let want = lines_by_line_buffer(&path);
            assert_eq!(lines_by_read_line_into(&path), want, "{name}");
        }
    }
}
