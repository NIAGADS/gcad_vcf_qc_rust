//! Tabix/CSI index resolver for the flash reader.
//!
//! This module reads .tbi (tabix) or .csi indexes and resolves genomic regions
//! to BGZF virtual positions for efficient seeking.

use super::bgzf::BgzfReader;
use anyhow::{bail, Context, Result};
use noodles_core::region::Interval;
use noodles_core::Position;
use noodles_csi::binning_index::BinningIndex;
use noodles_csi as csi;
use noodles_tabix as tabix;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Resolved region information containing virtual positions for seeking.
#[derive(Debug, Clone)]
pub struct ResolvedRegion {
    /// Start virtual position (compressed_offset << 16 | uncompressed_offset)
    pub start_vpos: u64,
    /// End virtual position
    pub end_vpos: u64,
    /// Merged chunks for the region
    pub chunks: Vec<(u64, u64)>,
}

/// Type of index loaded
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndexType {
    /// Tabix index (.tbi)
    Tabix,
    /// CSI index (.csi)
    Csi,
}

/// Internal enum to hold either a tabix or CSI index
enum IndexInner {
    Tabix(tabix::Index),
    Csi(csi::Index),
}

/// Tabix/CSI index resolver for region-based queries.
///
/// Supports both .tbi (tabix) and .csi indexes for VCF files.
pub struct TabixResolver {
    /// The loaded index (tabix or CSI)
    index: IndexInner,
    /// Chromosome name to reference sequence ID mapping
    chrom_to_id: HashMap<String, usize>,
    /// Type of index loaded
    index_type: IndexType,
    /// Path to the index file
    index_path: PathBuf,
}

impl TabixResolver {
    /// Load a tabix index from a .tbi file path.
    ///
    /// # Arguments
    /// * `tbi_path` - Path to the .tbi index file
    pub fn new<P: AsRef<Path>>(tbi_path: P) -> Result<Self> {
        let tbi_path = tbi_path.as_ref();

        log::debug!("Loading tabix index from {:?}", tbi_path);

        let index = tabix::fs::read(tbi_path)
            .with_context(|| format!("Failed to read tabix index: {:?}", tbi_path))?;

        // Build chromosome name to ID mapping from the index header
        let mut chrom_to_id = HashMap::new();
        if let Some(header) = index.header() {
            for (idx, name) in header.reference_sequence_names().iter().enumerate() {
                let name_str = String::from_utf8_lossy(name.as_ref()).to_string();
                chrom_to_id.insert(name_str, idx);
            }
        }

        log::debug!(
            "Tabix index loaded: {} reference sequences",
            chrom_to_id.len()
        );

        Ok(Self {
            index: IndexInner::Tabix(index),
            chrom_to_id,
            index_type: IndexType::Tabix,
            index_path: tbi_path.to_path_buf(),
        })
    }

    /// Load a CSI index from a .csi file path.
    ///
    /// # Arguments
    /// * `csi_path` - Path to the .csi index file
    pub fn new_csi<P: AsRef<Path>>(csi_path: P) -> Result<Self> {
        let csi_path = csi_path.as_ref();

        log::debug!("Loading CSI index from {:?}", csi_path);

        let index = csi::fs::read(csi_path)
            .with_context(|| format!("Failed to read CSI index: {:?}", csi_path))?;

        // Build chromosome name to ID mapping from the index header
        let mut chrom_to_id = HashMap::new();
        if let Some(header) = index.header() {
            for (idx, name) in header.reference_sequence_names().iter().enumerate() {
                let name_str = String::from_utf8_lossy(name.as_ref()).to_string();
                chrom_to_id.insert(name_str, idx);
            }
        }

        log::debug!(
            "CSI index loaded: {} reference sequences",
            chrom_to_id.len()
        );

        Ok(Self {
            index: IndexInner::Csi(index),
            chrom_to_id,
            index_type: IndexType::Csi,
            index_path: csi_path.to_path_buf(),
        })
    }

    /// Load an index for a VCF file.
    ///
    /// Tries .tbi first, then .csi if .tbi doesn't exist.
    ///
    /// # Arguments
    /// * `vcf_path` - Path to the VCF file (will look for vcf_path.tbi or vcf_path.csi)
    pub fn for_vcf<P: AsRef<Path>>(vcf_path: P) -> Result<Self> {
        let vcf_path = vcf_path.as_ref();
        let tbi_path = format!("{}.tbi", vcf_path.display());
        let csi_path = format!("{}.csi", vcf_path.display());

        // Try .tbi first
        if Path::new(&tbi_path).exists() {
            log::debug!("Found .tbi index: {}", tbi_path);
            return Self::new(&tbi_path);
        }

        // Try .csi next
        if Path::new(&csi_path).exists() {
            log::debug!("Found .csi index: {}", csi_path);
            return Self::new_csi(&csi_path);
        }

        bail!(
            "No index file found for VCF. Tried:\n  - {}\n  - {}",
            tbi_path,
            csi_path
        );
    }

    /// Get the type of index loaded
    pub fn index_type(&self) -> IndexType {
        self.index_type
    }

    /// Get the path to the index file
    pub fn index_path(&self) -> &Path {
        &self.index_path
    }

    /// Resolve a genomic region to virtual positions.
    ///
    /// # Arguments
    /// * `chrom` - Chromosome name
    /// * `start` - Start position (1-based, inclusive)
    /// * `end` - End position (1-based, inclusive)
    ///
    /// # Returns
    /// * `Ok(Some(ResolvedRegion))` - Region resolved successfully
    /// * `Ok(None)` - No data in the region (empty result)
    /// * `Err(_)` - Error resolving region
    pub fn resolve(&self, chrom: &str, start: u64, end: u64) -> Result<Option<ResolvedRegion>> {
        // Look up reference sequence ID
        let ref_id = match self.chrom_to_id.get(chrom) {
            Some(&id) => id,
            None => {
                let index_type_str = match self.index_type {
                    IndexType::Tabix => "tabix",
                    IndexType::Csi => "CSI",
                };
                log::debug!(
                    "Chromosome '{}' not found in {} index, available: {:?}",
                    chrom,
                    index_type_str,
                    self.chrom_to_id.keys().collect::<Vec<_>>()
                );
                bail!(
                    "Chromosome '{}' not found in {} index. Available: {}",
                    chrom,
                    index_type_str,
                    self.chrom_to_id
                        .keys()
                        .cloned()
                        .collect::<Vec<_>>()
                        .join(", ")
                );
            }
        };

        // Create interval from positions
        let start_pos = Position::try_from(start as usize)
            .map_err(|e| anyhow::anyhow!("Invalid start position {}: {}", start, e))?;
        let end_pos = Position::try_from(end as usize)
            .map_err(|e| anyhow::anyhow!("Invalid end position {}: {}", end, e))?;
        let interval = Interval::from(start_pos..=end_pos);

        let chunks = match &self.index {
            IndexInner::Tabix(idx) => region_chunks(idx, ref_id, interval),
            IndexInner::Csi(idx) => region_chunks(idx, ref_id, interval),
        }
        .with_context(|| format!("Failed to query index for {}:{}-{}", chrom, start, end))?;

        if chunks.is_empty() {
            log::debug!(
                "No chunks found in tabix index for region {}:{}-{}",
                chrom,
                start,
                end
            );
            return Ok(None);
        }

        // Merge overlapping chunks for efficiency
        let merged = noodles_csi::binning_index::merge_chunks(&chunks);

        log::debug!(
            "Region {}:{}-{} resolved to {} chunk(s) (merged from {})",
            chrom,
            start,
            end,
            merged.len(),
            chunks.len()
        );

        // Extract virtual positions
        let chunk_positions: Vec<(u64, u64)> = merged
            .iter()
            .map(|c| (u64::from(c.start()), u64::from(c.end())))
            .collect();

        // Get overall start/end
        let start_vpos = chunk_positions
            .first()
            .map(|(s, _)| *s)
            .unwrap_or(0);
        let end_vpos = chunk_positions
            .last()
            .map(|(_, e)| *e)
            .unwrap_or(0);

        Ok(Some(ResolvedRegion {
            start_vpos,
            end_vpos,
            chunks: chunk_positions,
        }))
    }

    /// Where a reader of `chrom:start-end` should start: the virtual position of the first record in
    /// the region's index chunks that is not a `chrom` record starting before `start` (normally the
    /// first record with POS >= `start`), or `None` when no record in the chunks starts at or after
    /// `start`, so the region is empty.
    ///
    /// The chunks are read in order, jumping over the gaps between them as htslib's iterator does.
    /// Reading straight on from the first chunk can cost tens of GB: noodles' CSI writer (used by
    /// varoco-export) stores for every bin the smallest first-record offset of the bin and all its
    /// ancestors, so one short record that straddles a 1 Mb boundary becomes the start of every bin
    /// after it up to the next 8 Mb boundary, and its chunk is the first one the query returns.
    ///
    /// Every record that starts in the region lies in one of its chunks and the file is sorted, so
    /// every record from the returned position up to the first one past `end` is in the region.
    pub fn region_start(
        &self,
        bgzf: &mut BgzfReader,
        chrom: &str,
        start: u64,
        end: u64,
    ) -> Result<Option<u64>> {
        let Some(resolved) = self.resolve(chrom, start, end)? else {
            return Ok(None);
        };
        let mut head = Vec::with_capacity(LINE_HEAD);
        for &(chunk_start, chunk_end) in &resolved.chunks {
            bgzf.seek_to_virtual_position(chunk_start)?;
            while !bgzf.fill_buf()?.is_empty() && bgzf.virtual_position() < chunk_end {
                let line_start = bgzf.virtual_position();
                read_line_head(bgzf, &mut head)?;
                if !starts_before(&head, chrom, start) {
                    log::info!(
                        "Region {}:{}-{}: first record at compressed offset {}, {:.1} MB past the \
                         index's first chunk ({} chunks, gaps between them skipped)",
                        chrom,
                        start,
                        end,
                        line_start >> 16,
                        (line_start >> 16).saturating_sub(resolved.start_vpos >> 16) as f64 / 1e6,
                        resolved.chunks.len()
                    );
                    return Ok(Some(line_start));
                }
            }
        }
        log::info!(
            "Region {}:{}-{}: no record in its {} index chunks starts at or after {}",
            chrom,
            start,
            end,
            resolved.chunks.len(),
            start
        );
        Ok(None)
    }

    /// Get the list of available chromosomes in the index.
    pub fn chromosomes(&self) -> Vec<&str> {
        self.chrom_to_id.keys().map(|s| s.as_str()).collect()
    }

    /// Check if a chromosome is present in the index.
    pub fn has_chromosome(&self, chrom: &str) -> bool {
        self.chrom_to_id.contains_key(chrom)
    }
}

/// Every chunk of every bin of `ref_id` that overlaps `interval`, unsorted.
///
/// Unlike the index's own query, no chunk is dropped for ending before the first-record offset the
/// index stores for the region's start (a bin's `loffset`, or a `.tbi`'s linear index). A CSI built
/// by noodles' indexer, as varoco-export builds it, gives each bin the offset of the first record
/// filed in that bin itself, not of the first record in its range. When nothing starts in the
/// region's first 16 kb bin, the query falls back to a larger bin's offset, which can lie after
/// records of the region: when a contig's first records lie at 49,152-65,535 and a deletion at
/// 65,535 straddles 65,536, the 0-128 kb bin's offset is the deletion's, so a region starting
/// before 49,152 lost the records before it (htslib skips them too). [`TabixResolver::region_start`] skips the records before the start instead.
fn region_chunks<I>(
    index: &csi::binning_index::Index<I>,
    ref_id: usize,
    interval: Interval,
) -> std::io::Result<Vec<csi::binning_index::index::reference_sequence::bin::Chunk>>
where
    I: csi::binning_index::index::reference_sequence::Index,
{
    let Some(reference_sequence) = index.reference_sequences().get(ref_id) else {
        return Ok(Vec::new());
    };
    let bins = reference_sequence.query(index.min_shift(), index.depth(), interval)?;
    Ok(bins.iter().flat_map(|bin| bin.chunks()).copied().collect())
}

/// Bytes kept from the start of each line while looking for a region's first record: enough for
/// CHROM and POS.
const LINE_HEAD: usize = 1024;

/// Read one line from `bgzf` (through its newline), keeping its first [`LINE_HEAD`] bytes in `head`.
fn read_line_head(bgzf: &mut BgzfReader, head: &mut Vec<u8>) -> Result<()> {
    head.clear();
    loop {
        let buf = bgzf.fill_buf()?;
        if buf.is_empty() {
            return Ok(());
        }
        let newline = memchr::memchr(b'\n', buf);
        let line_part = newline.unwrap_or(buf.len());
        let keep = line_part.min(LINE_HEAD.saturating_sub(head.len()));
        head.extend_from_slice(&buf[..keep]);
        let used = newline.map_or(buf.len(), |i| i + 1);
        bgzf.consume(used);
        if newline.is_some() {
            return Ok(());
        }
    }
}

/// Whether the line starting with `head` is a `chrom` record with POS before `start`. Anything
/// else (a record at or after `start`, another contig, a line it cannot parse) ends the search, so
/// the reader's own filter sees it.
fn starts_before(head: &[u8], chrom: &str, start: u64) -> bool {
    let mut fields = head.splitn(3, |&b| b == b'\t');
    fields.next() == Some(chrom.as_bytes())
        && fields
            .next()
            .and_then(|pos| std::str::from_utf8(pos).ok()?.parse::<u64>().ok())
            .is_some_and(|pos| pos < start)
}

/// Decode a BGZF virtual position into its components.
///
/// # Arguments
/// * `vpos` - Virtual position (compressed_offset << 16 | uncompressed_offset)
///
/// # Returns
/// * `(compressed_offset, uncompressed_offset)` tuple
#[inline]
pub fn decode_virtual_position(vpos: u64) -> (u64, u16) {
    let compressed_offset = vpos >> 16;
    let uncompressed_offset = (vpos & 0xFFFF) as u16;
    (compressed_offset, uncompressed_offset)
}

/// Encode a BGZF virtual position from its components.
///
/// # Arguments
/// * `compressed_offset` - Byte offset of the compressed BGZF block
/// * `uncompressed_offset` - Byte offset within the uncompressed block
///
/// # Returns
/// * Encoded virtual position
#[inline]
pub fn encode_virtual_position(compressed_offset: u64, uncompressed_offset: u16) -> u64 {
    (compressed_offset << 16) | (uncompressed_offset as u64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flash_vcf::bgzf::LineBuffer;
    use crate::flash_vcf::test_support::{seek_records, write_seek_vcf, SEEK_REGIONS};

    /// The start (CHROM, POS, ID) of the line at `vpos`.
    fn line_at(path: &Path, vpos: u64) -> String {
        let mut bgzf = BgzfReader::new(path).unwrap();
        bgzf.seek_to_virtual_position(vpos).unwrap();
        let mut lines = LineBuffer::new();
        let line = lines.read_line(&mut bgzf).unwrap().unwrap();
        let head: Vec<&[u8]> = line.splitn(4, |&b| b == b'\t').take(3).collect();
        String::from_utf8_lossy(&head.join(&b'\t')).into_owned()
    }

    #[test]
    fn region_start_jumps_the_gaps_between_index_chunks() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        let resolver = TabixResolver::for_vcf(&path).unwrap();
        // The index's own start for the region is the straddling record ~2 Mb before it.
        let resolved = resolver.resolve("chr1", 3_000_000, 3_001_000).unwrap().unwrap();
        assert_eq!(line_at(&path, resolved.start_vpos), "chr1\t1048575\t.");

        let mut bgzf = BgzfReader::new(&path).unwrap();
        let vpos = resolver.region_start(&mut bgzf, "chr1", 3_000_000, 3_001_000).unwrap();
        assert_eq!(line_at(&path, vpos.unwrap()), "chr1\t3000000\t.");
    }

    /// For every fixture region, the start is the file's first record of that contig at or after
    /// the region start, or `None` when the contig has none.
    #[test]
    fn region_start_is_the_first_record_at_or_after_the_start() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        let resolver = TabixResolver::for_vcf(&path).unwrap();
        let records = seek_records();
        for &(chrom, start, end) in SEEK_REGIONS {
            let mut bgzf = BgzfReader::new(&path).unwrap();
            let got = resolver.region_start(&mut bgzf, chrom, start, end).unwrap();
            let want = records.iter().find(|r| r.chrom == chrom && r.pos >= start);
            assert_eq!(
                got.map(|vpos| line_at(&path, vpos)),
                want.map(|r| format!("{}\t{}\t.", r.chrom, r.pos)),
                "{chrom}:{start}-{end}"
            );
        }
    }

    #[test]
    fn region_start_on_a_contig_without_index_data_is_none() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_seek_vcf(dir.path());
        let resolver = TabixResolver::for_vcf(&path).unwrap();
        let mut bgzf = BgzfReader::new(&path).unwrap();
        assert_eq!(resolver.region_start(&mut bgzf, "chr2", 2_000, 3_000).unwrap(), None);
    }

    #[test]
    fn test_virtual_position_encoding() {
        // Test round-trip encoding/decoding
        let compressed = 12345678u64;
        let uncompressed = 1234u16;
        let vpos = encode_virtual_position(compressed, uncompressed);
        let (dec_compressed, dec_uncompressed) = decode_virtual_position(vpos);
        assert_eq!(dec_compressed, compressed);
        assert_eq!(dec_uncompressed, uncompressed);
    }

    #[test]
    fn test_virtual_position_zero() {
        let (compressed, uncompressed) = decode_virtual_position(0);
        assert_eq!(compressed, 0);
        assert_eq!(uncompressed, 0);
    }

    #[test]
    fn test_virtual_position_max_uncompressed() {
        // Maximum uncompressed offset within a block is 65535 (16 bits)
        let vpos = encode_virtual_position(100, 65535);
        let (compressed, uncompressed) = decode_virtual_position(vpos);
        assert_eq!(compressed, 100);
        assert_eq!(uncompressed, 65535);
    }
}
