//! Shared helpers for flash reader tests.

use std::io::Write;
use std::path::PathBuf;

/// Write `vcf_text` as a BGZF file named `test.vcf.gz` inside `dir`.
pub fn write_bgzf_vcf(dir: &std::path::Path, vcf_text: &str) -> PathBuf {
    let path = dir.join("test.vcf.gz");
    let file = std::fs::File::create(&path).unwrap();
    let mut writer = noodles_bgzf::io::Writer::new(file);
    writer.write_all(vcf_text.as_bytes()).unwrap();
    writer.finish().unwrap();
    path
}

/// A 3-sample VCF whose FORMAT is `format`; each entry of `samples` is one
/// full sample column for the single record.
pub fn three_sample_vcf(format: &str, samples: [&str; 3]) -> String {
    format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=1000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n\
         chr1\t100\t.\tA\tC\t50\tPASS\t.\t{}\t{}\t{}\t{}\n",
        format, samples[0], samples[1], samples[2]
    )
}

pub const VAROCO_FORMAT: &str = "GT:DP:AD:SB:GQ:PL:RNC";
pub const VAROCO_SAMPLES: [&str; 3] = [
    "./.:3:1,2:0,0,0,0:5:0,0,0:.,.",
    "./.:3:1,2:0,0,0,0:5:0,0,0:1,.",
    "./.:3:1,2:0,0,0,0:5:0,0,0:1,1",
];

/// One record of the region-seek fixture.
pub struct SeekRecord {
    pub chrom: &'static str,
    pub pos: u64,
    ref_allele: String,
    alt: &'static str,
    info: String,
}

impl SeekRecord {
    fn new(chrom: &'static str, pos: u64, ref_allele: &str, alt: &'static str) -> Self {
        Self { chrom, pos, ref_allele: ref_allele.to_string(), alt, info: ".".to_string() }
    }

    fn line(&self) -> String {
        format!(
            "{}\t{}\t.\t{}\t{}\t50\tPASS\t{}\tGT\t0/1\n",
            self.chrom, self.pos, self.ref_allele, self.alt, self.info
        )
    }
}

/// Records of the region-seek fixture, sorted as in the file.
///
/// - chr1:1048575 is a 4-base record that straddles the 1 Mb bin boundary at 1,048,576, so the
///   index files it in the 0-8 Mb bin. noodles' CSI writer stores, for every bin, the smallest
///   first-record offset of the bin and all its ancestors, so every later bin up to 8 Mb points back
///   to it, and an index query for chr1:3000000 starts with that record's chunk.
/// - A grid of SNVs every 200 bp fills 1.05-3 Mb (the data a reader that reads straight on from the
///   first chunk has to skip), then two records at 3,000,000 (a split multi-allelic site) and a short
///   grid to 3,002,000. Two lines (2,999,900 and 3,000,400) are about 150 KB long, so they span
///   several BGZF blocks.
/// - chr1:5000000 is a 5 kb deletion; nothing starts in 5,002,000-5,003,000, which it overlaps.
/// - chr1:8000000 is a 3 kb deletion and the last chr1 record: chr1:8001000-8002000 has index chunks
///   but none of them holds a record starting in the region.
/// - chr2 has ten SNVs at 100..1000.
/// - chr3 starts like a real contig: its first records lie in the 16 kb bin at 49,152-65,535, and an
///   11-base deletion at 65,535 straddles 65,536, so the index files it in the 0-128 kb bin above.
///   Nothing starts before 49,152, so for a region starting there the index has no 16 kb bin and
///   the 0-128 kb bin's first-record offset is the deletion's, after the records at 60,009-60,013.
pub fn seek_records() -> Vec<SeekRecord> {
    let mut records = vec![SeekRecord::new("chr1", 1_048_575, "ACGT", "A")];
    let long_info = format!("LONG={}", "A".repeat(150_000));
    for pos in (1_048_700..=2_999_900).step_by(200) {
        records.push(SeekRecord::new("chr1", pos, "A", "C"));
    }
    records.push(SeekRecord::new("chr1", 3_000_000, "A", "C"));
    records.push(SeekRecord::new("chr1", 3_000_000, "A", "G"));
    for pos in (3_000_200..=3_002_000).step_by(200) {
        records.push(SeekRecord::new("chr1", pos, "A", "C"));
    }
    for record in records.iter_mut().filter(|r| r.pos == 2_999_900 || r.pos == 3_000_400) {
        record.info = long_info.clone();
    }
    records.push(SeekRecord::new("chr1", 5_000_000, &"A".repeat(5_000), "A"));
    records.push(SeekRecord::new("chr1", 5_010_000, "A", "C"));
    records.push(SeekRecord::new("chr1", 8_000_000, &"A".repeat(3_000), "A"));
    for pos in (100..=1_000).step_by(100) {
        records.push(SeekRecord::new("chr2", pos, "A", "C"));
    }
    for pos in [60_009, 60_010, 60_013] {
        records.push(SeekRecord::new("chr3", pos, "C", "T"));
    }
    records.push(SeekRecord::new("chr3", 65_535, "TCATACCATTC", "T"));
    for pos in [65_536, 65_537, 70_000] {
        records.push(SeekRecord::new("chr3", pos, "C", "G"));
    }
    records
}

/// Write [`seek_records`] as `seek.vcf.gz` in `dir`, with a `.csi` built by noodles' indexer the way
/// varoco-export builds it (each record's chunk is its own bytes; its end is POS + len(REF) - 1).
pub fn write_seek_vcf(dir: &std::path::Path) -> PathBuf {
    use noodles_csi::binning_index::index::header::{Format, ReferenceSequenceNames};
    use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
    use noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex;
    use noodles_csi::binning_index::index::Header;
    use noodles_csi::binning_index::Indexer;

    let path = dir.join("seek.vcf.gz");
    let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&path).unwrap());
    writer
        .write_all(
            b"##fileformat=VCFv4.2\n\
              ##contig=<ID=chr1,length=10000000>\n\
              ##contig=<ID=chr2,length=1000000>\n\
              ##contig=<ID=chr3,length=1000000>\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        )
        .unwrap();
    let mut names = ReferenceSequenceNames::new();
    let mut indexer = Indexer::<BinnedIndex>::default();
    for record in seek_records() {
        let (id, _) = names.insert_full(record.chrom.as_bytes().into());
        let start = writer.virtual_position();
        writer.write_all(record.line().as_bytes()).unwrap();
        let end = writer.virtual_position();
        let first = noodles_core::Position::try_from(record.pos as usize).unwrap();
        let last = noodles_core::Position::try_from(record.pos as usize + record.ref_allele.len() - 1)
            .unwrap();
        indexer.add_record(Some((id, first, last, true)), Chunk::new(start, end)).unwrap();
    }
    writer.finish().unwrap();
    let count = names.len();
    let header = Header::builder()
        .set_format(Format::Vcf)
        .set_reference_sequence_name_index(0)
        .set_start_position_index(1)
        .set_end_position_index(None)
        .set_line_comment_prefix(b'#')
        .set_line_skip_count(0)
        .set_reference_sequence_names(names)
        .build();
    let index = indexer.set_header(header).build(count);
    let mut csi = noodles_csi::io::Writer::new(
        std::fs::File::create(format!("{}.csi", path.display())).unwrap(),
    );
    csi.write_index(&index).unwrap();
    path
}

/// The (chrom, pos) of the fixture records in `chrom:start-end` (POS within the region).
pub fn seek_expected(chrom: &str, start: u64, end: u64) -> Vec<(String, u32)> {
    seek_records()
        .into_iter()
        .filter(|r| r.chrom == chrom && (start..=end).contains(&r.pos))
        .map(|r| (r.chrom.to_string(), r.pos as u32))
        .collect()
}

/// Regions over the seek fixture that cover each case: before, at and after the straddling record,
/// the gap the index makes a reader skip, the split multi-allelic site, long lines, a region a
/// deletion overlaps but nothing starts in (with and without a later record in the chunks), the
/// whole contig, the second contig, and regions of the third contig starting before its first
/// record (in its first 16 kb bin and in a later empty one), at it, and in its own 16 kb bin.
pub const SEEK_REGIONS: &[(&str, u64, u64)] = &[
    ("chr1", 1, 10),
    ("chr1", 1, 1_048_575),
    ("chr1", 1_048_575, 1_048_575),
    ("chr1", 1_048_576, 1_049_000),
    ("chr1", 2_999_900, 3_000_000),
    ("chr1", 3_000_000, 3_001_000),
    ("chr1", 3_000_001, 3_000_200),
    ("chr1", 5_002_000, 5_003_000),
    ("chr1", 4_999_000, 5_010_000),
    ("chr1", 8_001_000, 8_002_000),
    ("chr1", 1, 10_000_000),
    ("chr2", 150, 450),
    ("chr2", 1, 1_000_000),
    ("chr3", 1, 100_000),
    ("chr3", 20_000, 65_535),
    ("chr3", 1, 60_009),
    ("chr3", 60_009, 65_536),
    ("chr3", 50_000, 60_012),
];

/// Every (chrom, pos) a reader returns after `set_region(chrom, start, end)`.
pub fn region_positions(
    reader: &mut dyn crate::variant_reader::VariantReader,
    chrom: &str,
    start: u64,
    end: u64,
) -> Vec<(String, u32)> {
    reader.set_region(chrom, start, end).unwrap();
    let mut out = Vec::new();
    while let Some(v) = reader.next_variant().unwrap() {
        out.push((v.chrom.clone(), v.pos));
    }
    out
}
