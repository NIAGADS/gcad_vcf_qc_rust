//! Restores the genotypes varoco masked, using the companion `qc.parquet` rows.
//!
//! The companion rows arrive as per-site groups in VCF order. For each VCF record the
//! restorer merges the matching group, puts `gt_before` back into every masked cell (so the
//! normal QC fails it exactly as it would on an unmasked export) and cross-checks the rows
//! against the VCF so that a wrong, missing or truncated companion stops the run.

use anyhow::{bail, Context, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::iter::Peekable;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use super::{SampleColumnMap, SiteGroup, VarocoQc};
use crate::flash_vcf::{RNC_HAP1_EMPTY, RNC_HAP2_EMPTY};
use crate::variant_reader::UnifiedVariant;

/// The run stops when this many consecutive VCF records each have an unexplained cell.
pub const MAX_CONSECUTIVE_UNEXPLAINED_SITES: usize = 100;

const NOT_PARSED: u32 = u32::MAX;

/// Counts restored cells by `gt_before`: one slot per pair of i8 alleles, so counting is an
/// increment (a map update per cell was a third of the restore time on a large export).
struct GtCounts(Box<[u64]>);

impl GtCounts {
    fn new() -> Self {
        Self(vec![0; 1 << 16].into_boxed_slice())
    }

    fn slot((a, b): (i8, i8)) -> usize {
        (usize::from(a as u8) << 8) | usize::from(b as u8)
    }

    fn add(&mut self, gt: (i8, i8)) {
        self.0[Self::slot(gt)] += 1;
    }

    /// The counts by `gt_before` text.
    fn by_text(&self) -> BTreeMap<String, u64> {
        self.0
            .iter()
            .enumerate()
            .filter(|&(_, &n)| n > 0)
            .map(|(slot, &n)| (gt_text(((slot >> 8) as u8 as i8, slot as u8 as i8)), n))
            .collect()
    }
}

/// Cells whose GT is ./. and whose RNC is empty on both haplotypes. Before restoring, these
/// are the cells that are unexplained unless a companion row restores them. Written so that
/// it vectorizes.
fn count_missing_both_empty(gt: &[i8], rnc: &[u8]) -> u64 {
    let (pairs, _) = gt.as_chunks::<2>();
    pairs
        .chunks(4096)
        .zip(rnc.chunks(4096))
        .map(|(pairs, rnc)| {
            let n: u32 = pairs
                .iter()
                .zip(rnc)
                .map(|(g, &r)| {
                    let missing = u16::from_ne_bytes([g[0] as u8, g[1] as u8]) == u16::MAX;
                    u32::from(missing & (r == RNC_BOTH_EMPTY))
                })
                .sum();
            u64::from(n)
        })
        .sum()
}

/// A wait for the companion stream at least this long counts as a stall.
const STALL: Duration = Duration::from_millis(10);

/// Time the main thread spent waiting for the next companion group.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct StreamWait {
    pub total: Duration,
    /// Waits of at least [`STALL`]
    pub stalls: u64,
    pub longest: Duration,
}

impl StreamWait {
    fn note(&mut self, waited: Duration) {
        self.total += waited;
        if waited >= STALL {
            self.stalls += 1;
        }
        self.longest = self.longest.max(waited);
    }
}
const RNC_BOTH_EMPTY: u8 = RNC_HAP1_EMPTY | RNC_HAP2_EMPTY;

pub struct RestorerConfig {
    /// Thresholds the export was masked with.
    pub varoco: VarocoQc,
    /// Chromosome the companions belong to; every VCF record must be on it. `None` when every
    /// companion file is empty.
    pub chrom: Option<String>,
    pub column_map: SampleColumnMap,
    /// Parsed-sample index of each full-header column, `u32::MAX` when not parsed.
    pub parsed_index_of_column: Vec<u32>,
    pub parsed_sample_names: Vec<String>,
    /// Total companion row count; `Some` only for whole-file runs.
    pub expected_rows: Option<u64>,
    /// Largest position of any companion row (the maximum footer `last_pos` over the files that
    /// have rows); `None` when every file is empty. An unexplained cell after it is an error, and
    /// with `None` every unexplained cell is.
    pub last_companion_pos: Option<u32>,
    pub unexplained_path: PathBuf,
}

type GroupIter = Peekable<Box<dyn Iterator<Item = Result<SiteGroup>> + Send>>;

pub struct Restorer {
    groups: GroupIter,
    config: RestorerConfig,
    unexplained_out: BufWriter<File>,
    /// Per parsed sample: restored at the current record. Reused across records.
    restored: Vec<bool>,
    /// The chromosome every record must be on: the companions', or the first record's when
    /// every companion file is empty. Rows are matched to records by position and ALT, not by
    /// chromosome.
    chrom: Option<String>,
    consecutive_unexplained_sites: usize,
    rows_read: u64,
    cells_restored: u64,
    restored_by_gt: GtCounts,
    sites_with_restorations: u64,
    unexplained_cells: u64,
    stream_wait: StreamWait,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct RestoreSummary {
    /// Companion rows taken from the stream, including rows of samples that are not parsed.
    pub rows_read: u64,
    pub cells_restored: u64,
    /// Restored cells keyed by their `gt_before` text ("0/0", "./1", ...).
    pub restored_by_gt: BTreeMap<String, u64>,
    pub sites_with_restorations: u64,
    /// Missing cells with RNC empty on both haplotypes and no companion row.
    pub unexplained_cells: u64,
    pub stream_wait: StreamWait,
}

impl RestoreSummary {
    pub fn log(&self) {
        log::info!("Companion rows read: {}", self.rows_read);
        log::info!("Cells restored: {}", self.cells_restored);
        log::info!("Sites with restorations: {}", self.sites_with_restorations);
        log::info!(
            "Unexplained cells (missing, RNC empty on both haplotypes, no companion row): {}",
            self.unexplained_cells
        );
        for (gt, n) in &self.restored_by_gt {
            log::info!("Restored cells with gt_before {gt}: {n}");
        }
        log::info!(
            "Waited for the companion stream: {:.3}s ({} waits of {} ms or more, longest {:.3}s)",
            self.stream_wait.total.as_secs_f64(),
            self.stream_wait.stalls,
            STALL.as_millis(),
            self.stream_wait.longest.as_secs_f64()
        );
    }
}

fn gt_text((a, b): (i8, i8)) -> String {
    let allele = |x: i8| {
        if x < 0 {
            ".".to_string()
        } else {
            x.to_string()
        }
    };
    format!("{}/{}", allele(a), allele(b))
}

/// `alt` is the comma-joined ALT string; compares it with the record's alleles without
/// building the joined string.
fn alt_matches(alt: &str, alleles: &[String]) -> bool {
    alt.split(',').eq(alleles.iter().map(String::as_str))
}

fn site_text(v: &UnifiedVariant) -> String {
    format!(
        "{}:{} {}>{}",
        v.chrom,
        v.pos,
        v.ref_allele,
        v.alt_alleles.join(",")
    )
}

impl Restorer {
    pub fn new(
        groups: Box<dyn Iterator<Item = Result<SiteGroup>> + Send>,
        config: RestorerConfig,
    ) -> Result<Self> {
        let path = config.unexplained_path.clone();
        let file =
            File::create(&path).with_context(|| format!("failed to create {}", path.display()))?;
        let mut unexplained_out = BufWriter::new(file);
        writeln!(unexplained_out, "CHROM\tPOS\tREF\tALT\tSAMPLE")
            .with_context(|| format!("failed to write {}", path.display()))?;
        let restored = vec![false; config.parsed_sample_names.len()];
        let chrom = config.chrom.clone();
        Ok(Self {
            groups: groups.peekable(),
            config,
            unexplained_out,
            restored,
            chrom,
            consecutive_unexplained_sites: 0,
            rows_read: 0,
            cells_restored: 0,
            restored_by_gt: GtCounts::new(),
            sites_with_restorations: 0,
            unexplained_cells: 0,
            stream_wait: StreamWait::default(),
        })
    }

    /// Restores the masked cells of `variant` from the companion group for its site and
    /// cross-checks the group against the record. Call once per VCF record, in file order.
    pub fn apply(&mut self, variant: &mut UnifiedVariant) -> Result<()> {
        match &self.chrom {
            Some(expected) if *expected == variant.chrom => {}
            Some(expected) if self.config.chrom.is_some() => bail!(
                "the companion files are for chromosome {expected}, but the VCF record at {} is on {}",
                site_text(variant),
                variant.chrom
            ),
            Some(expected) => bail!(
                "the VCF moves from chromosome {expected} to {} at {}; the companion files of a \
                 masked export cover one chromosome, so the VCF must too",
                variant.chrom,
                site_text(variant)
            ),
            None => self.chrom = Some(variant.chrom.clone()),
        }

        let n = self.config.parsed_sample_names.len();
        let Some(rnc) = variant.rnc_empty.as_deref() else {
            bail!(
                "no RNC data for the VCF record at {} (masked exports need RNC in FORMAT)",
                site_text(variant)
            );
        };
        if variant.gt.0 != 2 || variant.gt.1.len() != 2 * n || rnc.len() != n {
            bail!(
                "the VCF record at {} has ploidy {}, {} genotype values and {} RNC entries for {n} parsed samples",
                site_text(variant),
                variant.gt.0,
                variant.gt.1.len(),
                rnc.len()
            );
        }

        let candidates = count_missing_both_empty(&variant.gt.1, rnc);

        let group = self.take_matching_group(variant)?;
        self.restored.fill(false);
        let restored_candidates = match group {
            Some(group) => self.apply_group(variant, group)?,
            None => 0,
        };
        // A row restores only a cell that was ./. before, so the cells left unexplained are
        // the candidates no row restored; the per-cell search runs only when there are some.
        let unexplained_here = if candidates == restored_candidates {
            0
        } else {
            self.record_unexplained(variant)?
        };

        if unexplained_here > 0 {
            match self.config.last_companion_pos {
                Some(last) if variant.pos > last => {
                    self.flush_unexplained()?;
                    bail!(
                        "the companion files end at {}:{last}, but the VCF record at {} has {unexplained_here} \
                         missing cell(s) with empty RNC (they look masked) and no companion row; the last \
                         companion shard(s) are probably missing or truncated. Unexplained cells so far are \
                         in {}",
                        variant.chrom,
                        site_text(variant),
                        self.config.unexplained_path.display()
                    );
                }
                Some(_) => {}
                None => {
                    self.flush_unexplained()?;
                    bail!(
                        "the companion files have no rows, but the VCF record at {} has {unexplained_here} \
                         missing cell(s) with empty RNC (they look masked); the companion files are probably \
                         the wrong ones or truncated. Unexplained cells so far are in {}",
                        site_text(variant),
                        self.config.unexplained_path.display()
                    );
                }
            }
        }

        if unexplained_here == 0 {
            self.consecutive_unexplained_sites = 0;
        } else {
            self.consecutive_unexplained_sites += 1;
            if self.consecutive_unexplained_sites >= MAX_CONSECUTIVE_UNEXPLAINED_SITES {
                self.flush_unexplained()?;
                bail!(
                    "{} consecutive VCF records (the last is {}) have missing cells with empty RNC \
                     but no companion row; a companion shard is probably missing or truncated. \
                     Unexplained cells so far are in {}",
                    self.consecutive_unexplained_sites,
                    site_text(variant),
                    self.config.unexplained_path.display()
                );
            }
        }
        Ok(())
    }

    /// Takes the next companion group when it is for this record. Errors when the next group
    /// is for a position the VCF has already passed, or when the stream failed.
    fn take_matching_group(&mut self, variant: &UnifiedVariant) -> Result<Option<SiteGroup>> {
        let started = Instant::now();
        let next = self.groups.peek();
        self.stream_wait.note(started.elapsed());
        let take = match next {
            None => return Ok(None),
            // Consumed below so the stream's error is reported.
            Some(Err(_)) => true,
            Some(Ok(g)) => {
                if g.pos < variant.pos {
                    bail!(
                        "companion site {}:{} {}>{} is not in the VCF (the VCF is at {}); wrong \
                         companion files, or the VCF and companions are out of step",
                        variant.chrom,
                        g.pos,
                        g.ref_allele,
                        g.alt,
                        site_text(variant)
                    );
                }
                // Same position with different alleles belongs to a later record.
                g.pos == variant.pos
                    && g.ref_allele == variant.ref_allele
                    && alt_matches(&g.alt, &variant.alt_alleles)
            }
        };
        if !take {
            return Ok(None);
        }
        let item = self.groups.next().expect("peeked a group");
        item.map(Some).context("failed to read the companion files")
    }

    /// Restores the group's cells. Returns how many different cells with RNC empty on both
    /// haplotypes it restored.
    fn apply_group(&mut self, variant: &mut UnifiedVariant, group: SiteGroup) -> Result<u64> {
        self.rows_read += group.cells.len() as u64;
        let mut restored_candidates = 0u64;
        let n_alleles = variant.alt_alleles.len() + 1;
        let min_dp = self.config.varoco.min_dp;
        let min_gq = self.config.varoco.min_gq;
        let mut restored_here = 0u64;

        for cell in &group.cells {
            let Some(column) = self.config.column_map.column(cell.sample_idx) else {
                bail!(
                    "companion row at {} has sample_idx {} which is not one of the VCF's samples",
                    site_text(variant),
                    cell.sample_idx
                );
            };
            let parsed = match self.config.parsed_index_of_column.get(column) {
                Some(&NOT_PARSED) => continue,
                Some(&p) => p as usize,
                None => bail!(
                    "companion row at {} has sample_idx {} mapped to column {column}, beyond the VCF header's samples",
                    site_text(variant),
                    cell.sample_idx
                ),
            };
            let name = &self.config.parsed_sample_names[parsed];
            let (a, b) = cell.gt_before;

            if variant.gt.1[2 * parsed] != -1 || variant.gt.1[2 * parsed + 1] != -1 {
                bail!(
                    "companion row for sample {name} at {} is on a cell that is not missing in the VCF \
                     (GT {}); the sample mapping or the companion files are wrong",
                    site_text(variant),
                    gt_text((variant.gt.1[2 * parsed], variant.gt.1[2 * parsed + 1]))
                );
            }

            let needed = (if a >= 0 { RNC_HAP1_EMPTY } else { 0 })
                | (if b >= 0 { RNC_HAP2_EMPTY } else { 0 });
            let rnc = variant.rnc_empty.as_ref().expect("checked in apply")[parsed];
            if rnc & needed != needed {
                bail!(
                    "companion row for sample {name} at {} has gt_before {} but the VCF's RNC is not \
                     empty on every called haplotype; the sample mapping or the companion files are wrong",
                    site_text(variant),
                    gt_text(cell.gt_before)
                );
            }

            if min_dp != 0 && cell.fail_dp != (variant.dp[parsed] < min_dp) {
                bail!(
                    "companion row for sample {name} at {} has fail_dp={} but the VCF's DP is {} \
                     (varoco min_dp {min_dp})",
                    site_text(variant),
                    cell.fail_dp,
                    variant.dp[parsed]
                );
            }
            if min_gq != 0 && cell.fail_gq != (variant.gq[parsed] < min_gq) {
                bail!(
                    "companion row for sample {name} at {} has fail_gq={} but the VCF's GQ is {} \
                     (varoco min_gq {min_gq})",
                    site_text(variant),
                    cell.fail_gq,
                    variant.gq[parsed]
                );
            }

            if a.max(b) as i32 >= n_alleles as i32 {
                bail!(
                    "companion row for sample {name} at {} has gt_before {} with an allele beyond the \
                     record's {n_alleles} alleles",
                    site_text(variant),
                    gt_text(cell.gt_before)
                );
            }

            variant.gt.1[2 * parsed] = a;
            variant.gt.1[2 * parsed + 1] = b;
            if !self.restored[parsed] && rnc == RNC_BOTH_EMPTY {
                restored_candidates += 1;
            }
            self.restored[parsed] = true;
            self.restored_by_gt.add(cell.gt_before);
            restored_here += 1;
        }

        self.cells_restored += restored_here;
        if restored_here > 0 {
            self.sites_with_restorations += 1;
        }
        Ok(restored_candidates)
    }

    /// Writes every missing, both-RNC-empty cell that no row restored at this record to the
    /// unexplained TSV and returns how many there were.
    fn record_unexplained(&mut self, variant: &UnifiedVariant) -> Result<u64> {
        let rnc = variant.rnc_empty.as_ref().expect("checked in apply");
        let mut found = 0u64;
        for (parsed, ((gt, &rnc), &restored)) in variant
            .gt
            .1
            .as_chunks::<2>()
            .0
            .iter()
            .zip(rnc)
            .zip(&self.restored)
            .enumerate()
        {
            if gt[0] != -1 || gt[1] != -1 || rnc != RNC_BOTH_EMPTY || restored {
                continue;
            }
            found += 1;
            writeln!(
                self.unexplained_out,
                "{}\t{}\t{}\t{}\t{}",
                variant.chrom,
                variant.pos,
                variant.ref_allele,
                variant.alt_alleles.join(","),
                self.config.parsed_sample_names[parsed]
            )
            .with_context(|| {
                format!("failed to write {}", self.config.unexplained_path.display())
            })?;
        }
        self.unexplained_cells += found;
        Ok(found)
    }

    fn flush_unexplained(&mut self) -> Result<()> {
        self.unexplained_out.flush().with_context(|| {
            format!("failed to write {}", self.config.unexplained_path.display())
        })
    }

    /// Checks that all companion rows were used, flushes the unexplained-cell file and returns
    /// the totals.
    pub fn finish(mut self) -> Result<RestoreSummary> {
        let started = Instant::now();
        let next = self.groups.next();
        self.stream_wait.note(started.elapsed());
        match next {
            None => {}
            Some(Ok(g)) => bail!(
                "companion site {} {}>{} (and possibly later ones) was not reached in the VCF; \
                 wrong companion files, or the VCF and companions are out of step",
                g.pos,
                g.ref_allele,
                g.alt
            ),
            Some(Err(e)) => return Err(e.context("failed to read the companion files")),
        }
        if let Some(expected) = self.config.expected_rows {
            if expected != self.rows_read {
                bail!(
                    "the companion files hold {expected} rows but {} were matched to VCF records; \
                     wrong companion files, or a shard is missing or truncated",
                    self.rows_read
                );
            }
        }
        self.flush_unexplained()?;
        if self.unexplained_cells > 0 {
            log::warn!(
                "{} unexplained cell(s) (missing, RNC empty on both haplotypes, no companion row) \
                 were counted as Missing; they are listed in {}",
                self.unexplained_cells,
                self.config.unexplained_path.display()
            );
        }
        Ok(RestoreSummary {
            rows_read: self.rows_read,
            cells_restored: self.cells_restored,
            restored_by_gt: self.restored_by_gt.by_text(),
            sites_with_restorations: self.sites_with_restorations,
            unexplained_cells: self.unexplained_cells,
            stream_wait: self.stream_wait,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flash_vcf::{RNC_HAP1_EMPTY, RNC_HAP2_EMPTY};
    use crate::varoco_qc::stream::MaskedCell;

    const BOTH: u8 = RNC_HAP1_EMPTY | RNC_HAP2_EMPTY;

    fn variant(pos: u32, alt: &[&str], gt: &[(i8, i8)], rnc: &[u8]) -> UnifiedVariant {
        UnifiedVariant {
            chrom: "chr22".to_string(),
            pos,
            id: ".".to_string(),
            ref_allele: "A".to_string(),
            alt_alleles: alt.iter().map(|s| s.to_string()).collect(),
            qual: 0.0,
            filters: vec![],
            gt: (2, gt.iter().flat_map(|&(a, b)| [a, b]).collect()),
            dp: vec![30; gt.len()],
            gq: vec![30; gt.len()],
            ad: None,
            passthrough: None,
            rnc_empty: Some(rnc.to_vec()),
        }
    }

    fn cell(sample_idx: u32, gt_before: (i8, i8)) -> MaskedCell {
        MaskedCell {
            sample_idx,
            gt_before,
            fail_dp: false,
            fail_gq: false,
        }
    }

    fn group(pos: u32, alt: &str, cells: Vec<MaskedCell>) -> SiteGroup {
        SiteGroup {
            pos,
            ref_allele: "A".to_string(),
            alt: alt.to_string(),
            cells,
        }
    }

    fn groups(gs: Vec<SiteGroup>) -> Box<dyn Iterator<Item = Result<SiteGroup>> + Send> {
        Box::new(gs.into_iter().map(Ok))
    }

    struct Fixture {
        dir: tempfile::TempDir,
    }

    impl Fixture {
        fn new() -> Self {
            Self {
                dir: tempfile::tempdir().unwrap(),
            }
        }

        fn tsv(&self) -> PathBuf {
            self.dir.path().join("unexplained.tsv")
        }

        /// `n` samples; `sample_idx` i is column i and parsed sample i. The companions span every
        /// test position; tests of empty companion files set `last_companion_pos` to `None`.
        fn config(&self, n: u32) -> RestorerConfig {
            RestorerConfig {
                varoco: VarocoQc {
                    min_dp: 10,
                    min_gq: 20,
                },
                chrom: None,
                column_map: SampleColumnMap::from_columns((0..n).collect()),
                parsed_index_of_column: (0..n).collect(),
                parsed_sample_names: (0..n).map(|i| format!("S{i}")).collect(),
                expected_rows: None,
                last_companion_pos: Some(u32::MAX),
                unexplained_path: self.tsv(),
            }
        }

        fn restorer(&self, gs: Vec<SiteGroup>, n: u32) -> Restorer {
            Restorer::new(groups(gs), self.config(n)).unwrap()
        }
    }

    #[test]
    fn restores_gt_before_and_summarises() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(100, "G", vec![cell(1, (0, 1))])], 2);
        let mut v = variant(100, &["G"], &[(0, 0), (-1, -1)], &[0, BOTH]);
        r.apply(&mut v).unwrap();
        assert_eq!(v.gt.1, vec![0, 0, 0, 1]);
        let s = r.finish().unwrap();
        assert_eq!(s.rows_read, 1);
        assert_eq!(s.cells_restored, 1);
        assert_eq!(s.restored_by_gt, BTreeMap::from([("0/1".to_string(), 1)]));
        assert_eq!(s.sites_with_restorations, 1);
        assert_eq!(s.unexplained_cells, 0);
    }

    #[test]
    fn row_on_called_cell_is_error() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(100, "G", vec![cell(0, (0, 1))])], 1);
        let mut v = variant(100, &["G"], &[(0, 0)], &[0]);
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("not missing"), "{err}");
        assert!(
            err.contains("chr22") && err.contains("100") && err.contains("S0"),
            "{err}"
        );
    }

    #[test]
    fn rnc_must_cover_called_haplotypes() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(100, "G", vec![cell(0, (0, 0))])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[RNC_HAP2_EMPTY]);
        assert!(r.apply(&mut v).is_err());

        let mut r = fx.restorer(vec![group(100, "G", vec![cell(0, (-1, 1))])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[RNC_HAP2_EMPTY]);
        r.apply(&mut v).unwrap();
        assert_eq!(v.gt.1, vec![-1, 1]);
    }

    #[test]
    fn fail_flag_mismatch_is_error() {
        let fx = Fixture::new();
        let mut c = cell(0, (0, 0));
        c.fail_dp = true; // dp is 30, min_dp 10
        let mut r = fx.restorer(vec![group(100, "G", vec![c])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("fail_dp"), "{err}");

        let c = cell(0, (0, 0)); // fail_gq false
        let mut r = fx.restorer(vec![group(100, "G", vec![c])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        v.gq[0] = 5; // below min_gq 20, but the row says fail_gq false
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("fail_gq"), "{err}");
    }

    #[test]
    fn fail_flag_check_with_missing_and_zero_threshold() {
        let fx = Fixture::new();
        // Missing DP is parsed as 0, which is below min_dp 10.
        let mut c = cell(0, (0, 0));
        c.fail_dp = true;
        let mut r = fx.restorer(vec![group(100, "G", vec![c])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        v.dp[0] = 0;
        r.apply(&mut v).unwrap();

        // min_dp 0: the check is skipped.
        let mut config = fx.config(1);
        config.varoco.min_dp = 0;
        let mut r = Restorer::new(groups(vec![group(100, "G", vec![c])]), config).unwrap();
        let mut v = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        v.dp[0] = 0;
        r.apply(&mut v).unwrap();
    }

    #[test]
    fn companion_site_not_in_vcf_is_error() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(90, "G", vec![cell(0, (0, 0))])], 1);
        let mut v = variant(100, &["G"], &[(0, 0)], &[0]);
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("not in the VCF"), "{err}");
    }

    #[test]
    fn same_pos_group_matches_later_record() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(100, "AT", vec![cell(0, (0, 1))])], 1);
        let mut first = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        r.apply(&mut first).unwrap();
        assert_eq!(first.gt.1, vec![-1, -1]);
        let mut second = variant(100, &["AT"], &[(-1, -1)], &[BOTH]);
        r.apply(&mut second).unwrap();
        assert_eq!(second.gt.1, vec![0, 1]);
        let s = r.finish().unwrap();
        // The first record's cell has no row at that record, so it is unexplained.
        assert_eq!(s.cells_restored, 1);
        assert_eq!(s.unexplained_cells, 1);
    }

    #[test]
    fn excluded_sample_rows_are_skipped() {
        let fx = Fixture::new();
        let mut config = fx.config(3);
        config.parsed_index_of_column = vec![0, u32::MAX, 1];
        config.parsed_sample_names = vec!["S0".into(), "S2".into()];
        let mut r =
            Restorer::new(groups(vec![group(100, "G", vec![cell(1, (0, 1))])]), config).unwrap();
        let mut v = variant(100, &["G"], &[(0, 0), (0, 0)], &[0, 0]);
        r.apply(&mut v).unwrap();
        let s = r.finish().unwrap();
        assert_eq!(s.rows_read, 1);
        assert_eq!(s.cells_restored, 0);
    }

    #[test]
    fn allele_out_of_range_is_error() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(100, "G", vec![cell(0, (0, 3))])], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[BOTH]);
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("allele"), "{err}");
    }

    #[test]
    fn unexplained_cell_is_logged_and_left_missing() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 2);
        let mut v = variant(100, &["G", "T"], &[(0, 0), (-1, -1)], &[0, BOTH]);
        r.apply(&mut v).unwrap();
        assert_eq!(v.gt.1, vec![0, 0, -1, -1]);
        let s = r.finish().unwrap();
        assert_eq!(s.unexplained_cells, 1);
        let text = std::fs::read_to_string(fx.tsv()).unwrap();
        assert_eq!(
            text,
            "CHROM\tPOS\tREF\tALT\tSAMPLE\nchr22\t100\tA\tG,T\tS1\n"
        );
    }

    /// Every gt_before is counted under its own text, whatever its alleles (here up to the
    /// largest an i8 holds).
    #[test]
    fn restored_cells_are_counted_by_gt_before() {
        let fx = Fixture::new();
        let alts: Vec<String> = (1..=127).map(|i| format!("A{i}")).collect();
        let alt_refs: Vec<&str> = alts.iter().map(String::as_str).collect();
        let befores = [(0, 0), (0, 0), (-1, 1), (1, -1), (0, 127), (127, 127), (-1, -1)];
        let cells = (0..befores.len() as u32).map(|i| cell(i, befores[i as usize])).collect();
        let mut r = fx.restorer(vec![group(100, &alts.join(","), cells)], befores.len() as u32);
        let mut v = variant(100, &alt_refs, &[(-1, -1); 7], &[BOTH; 7]);
        r.apply(&mut v).unwrap();
        let s = r.finish().unwrap();
        let expected: BTreeMap<String, u64> = [
            ("0/0", 2),
            ("./1", 1),
            ("1/.", 1),
            ("0/127", 1),
            ("127/127", 1),
            ("./.", 1),
        ]
        .into_iter()
        .map(|(gt, n)| (gt.to_string(), n))
        .collect();
        assert_eq!(s.restored_by_gt, expected);
        assert_eq!(s.cells_restored, 7);
    }

    /// A cell restored to ./. keeps GT ./. and empty RNC but has its row, so only the cell
    /// without a row is unexplained.
    #[test]
    fn cell_restored_to_missing_is_not_unexplained() {
        let fx = Fixture::new();
        let mut r = fx.restorer(
            vec![group(100, "G", vec![cell(0, (-1, -1)), cell(1, (0, 0))])],
            3,
        );
        let mut v = variant(100, &["G"], &[(-1, -1); 3], &[BOTH; 3]);
        r.apply(&mut v).unwrap();
        assert_eq!(v.gt.1, vec![-1, -1, 0, 0, -1, -1]);
        let s = r.finish().unwrap();
        assert_eq!(s.unexplained_cells, 1);
        let text = std::fs::read_to_string(fx.tsv()).unwrap();
        assert_eq!(text, "CHROM\tPOS\tREF\tALT\tSAMPLE\nchr22\t100\tA\tG\tS2\n");
    }

    /// Two rows restoring the same cell to ./. count it once, so a cell without a row at the
    /// same record is still unexplained.
    #[test]
    fn duplicate_rows_do_not_hide_an_unexplained_cell() {
        let fx = Fixture::new();
        let mut r = fx.restorer(
            vec![group(100, "G", vec![cell(0, (-1, -1)), cell(0, (-1, -1))])],
            2,
        );
        let mut v = variant(100, &["G"], &[(-1, -1); 2], &[BOTH; 2]);
        r.apply(&mut v).unwrap();
        assert_eq!(r.finish().unwrap().unexplained_cells, 1);
        let text = std::fs::read_to_string(fx.tsv()).unwrap();
        assert!(text.ends_with("\tS1\n"), "{text}");
    }

    mod unexplained_props {
        use super::*;
        use proptest::prelude::*;

        /// One sample: its GT, its RNC, and the gt_before of each companion row for it
        /// (rows only on ./. cells, with gt_before the RNC allows; a second row only after ./.).
        fn sample() -> impl Strategy<Value = ((i8, i8), u8, Vec<(i8, i8)>)> {
            let gt = prop_oneof![Just((-1, -1)), Just((0, 0)), Just((0, 1)), Just((-1, 1))];
            (gt, 0u8..=3, 0usize..=2).prop_map(|(gt, rnc, rows)| {
                let mut befores = Vec::new();
                if gt == (-1, -1) {
                    for i in 0..rows {
                        let allowed: Vec<(i8, i8)> = [(-1, -1), (0, 0), (0, 1), (-1, 1), (1, -1)]
                            .into_iter()
                            .filter(|&(a, b)| {
                                let needed = (if a >= 0 { RNC_HAP1_EMPTY } else { 0 })
                                    | (if b >= 0 { RNC_HAP2_EMPTY } else { 0 });
                                rnc & needed == needed
                            })
                            .collect();
                        // After a row that restored a call, a second row would be an error.
                        let before = if i + 1 < rows { (-1, -1) } else { allowed[(rnc as usize + i) % allowed.len()] };
                        befores.push(before);
                    }
                }
                (gt, rnc, befores)
            })
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(2000))]
            #[test]
            fn unexplained_cells_are_the_missing_empty_rnc_cells_without_a_row(
                samples in prop::collection::vec(sample(), 1..12)
            ) {
                let fx = Fixture::new();
                let n = samples.len();
                let cells: Vec<MaskedCell> = samples
                    .iter()
                    .enumerate()
                    .flat_map(|(i, (_, _, befores))| befores.iter().map(move |&b| cell(i as u32, b)))
                    .collect();
                let gs = if cells.is_empty() { vec![] } else { vec![group(100, "G", cells)] };
                let mut r = fx.restorer(gs, n as u32);
                let gts: Vec<(i8, i8)> = samples.iter().map(|s| s.0).collect();
                let rnc: Vec<u8> = samples.iter().map(|s| s.1).collect();
                let mut v = variant(100, &["G"], &gts, &rnc);
                r.apply(&mut v).unwrap();
                let expected: Vec<String> = samples
                    .iter()
                    .enumerate()
                    .filter(|(_, (gt, rnc, befores))| *gt == (-1, -1) && *rnc == BOTH && befores.is_empty())
                    .map(|(i, _)| format!("S{i}"))
                    .collect();
                let s = r.finish().unwrap();
                prop_assert_eq!(s.unexplained_cells, expected.len() as u64);
                let text = std::fs::read_to_string(fx.tsv()).unwrap();
                let listed: Vec<String> = text
                    .lines()
                    .skip(1)
                    .map(|l| l.rsplit('\t').next().unwrap().to_string())
                    .collect();
                prop_assert_eq!(listed, expected);
            }
        }
    }

    #[test]
    fn one_sided_rnc_is_not_unexplained() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        let mut v = variant(100, &["G"], &[(-1, -1)], &[RNC_HAP2_EMPTY]);
        r.apply(&mut v).unwrap();
        assert_eq!(r.finish().unwrap().unexplained_cells, 0);
    }

    #[test]
    fn consecutive_unexplained_sites_stop_the_run() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        for i in 0..MAX_CONSECUTIVE_UNEXPLAINED_SITES - 1 {
            let mut v = variant(100 + i as u32, &["G"], &[(-1, -1)], &[BOTH]);
            r.apply(&mut v).unwrap();
        }
        let mut v = variant(1000, &["G"], &[(-1, -1)], &[BOTH]);
        let err = r.apply(&mut v).unwrap_err().to_string();
        assert!(err.contains("missing or truncated"), "{err}");
    }

    #[test]
    fn unexplained_cell_after_last_companion_row_is_error() {
        let fx = Fixture::new();
        let mut config = fx.config(2);
        config.last_companion_pos = Some(150);
        config.chrom = Some("chr22".to_string());
        let mut r = Restorer::new(groups(vec![]), config).unwrap();
        let err = r
            .apply(&mut variant(200, &["G"], &[(0, 0), (-1, -1)], &[0, BOTH]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("chr22:150"), "{err}");
        assert!(err.contains("missing or truncated"), "{err}");
        assert!(err.contains("unexplained.tsv"), "{err}");
        // The offending cell is on disk before the error is returned.
        let text = std::fs::read_to_string(fx.tsv()).unwrap();
        assert!(text.ends_with("chr22\t200\tA\tG\tS1\n"), "{text}");
    }

    /// With every companion file empty no cell can be explained, so the first unexplained cell
    /// stops the run, as one after the last companion row does.
    #[test]
    fn unexplained_cell_with_empty_companions_is_error() {
        let fx = Fixture::new();
        let mut config = fx.config(2);
        config.last_companion_pos = None;
        let mut r = Restorer::new(groups(vec![]), config).unwrap();
        // A fully called record is fine.
        r.apply(&mut variant(100, &["G"], &[(0, 0), (0, 1)], &[0, 0])).unwrap();
        let err = r
            .apply(&mut variant(200, &["G"], &[(0, 0), (-1, -1)], &[0, BOTH]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("no rows"), "{err}");
        assert!(err.contains("chr22:200"), "{err}");
        assert!(err.contains("unexplained.tsv"), "{err}");
        let text = std::fs::read_to_string(fx.tsv()).unwrap();
        assert!(text.ends_with("chr22\t200\tA\tG\tS1\n"), "{text}");
    }

    #[test]
    fn unexplained_cell_inside_companion_span_is_counted() {
        let fx = Fixture::new();
        let mut config = fx.config(1);
        config.last_companion_pos = Some(150);
        let mut r = Restorer::new(groups(vec![]), config).unwrap();
        // Inside and at the last companion position: counted, no error.
        r.apply(&mut variant(100, &["G"], &[(-1, -1)], &[BOTH])).unwrap();
        r.apply(&mut variant(150, &["G"], &[(-1, -1)], &[BOTH])).unwrap();
        // After it, a fully called record is fine.
        r.apply(&mut variant(200, &["G"], &[(0, 0)], &[0])).unwrap();
        assert_eq!(r.finish().unwrap().unexplained_cells, 2);
    }

    #[test]
    fn consecutive_stop_names_the_tsv() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        for i in 0..MAX_CONSECUTIVE_UNEXPLAINED_SITES - 1 {
            r.apply(&mut variant(100 + i as u32, &["G"], &[(-1, -1)], &[BOTH]))
                .unwrap();
        }
        let err = r
            .apply(&mut variant(1000, &["G"], &[(-1, -1)], &[BOTH]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("unexplained.tsv"), "{err}");
    }

    #[test]
    fn clean_site_resets_the_counter() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        let bad = MAX_CONSECUTIVE_UNEXPLAINED_SITES - 1;
        let mut pos = 100;
        for _ in 0..bad {
            r.apply(&mut variant(pos, &["G"], &[(-1, -1)], &[BOTH]))
                .unwrap();
            pos += 1;
        }
        r.apply(&mut variant(pos, &["G"], &[(0, 0)], &[0])).unwrap();
        pos += 1;
        for _ in 0..bad {
            r.apply(&mut variant(pos, &["G"], &[(-1, -1)], &[BOTH]))
                .unwrap();
            pos += 1;
        }
        assert_eq!(r.finish().unwrap().unexplained_cells, 2 * bad as u64);
    }

    #[test]
    fn leftover_groups_fail_finish() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![group(500, "G", vec![cell(0, (0, 0))])], 1);
        r.apply(&mut variant(100, &["G"], &[(0, 0)], &[0])).unwrap();
        let err = r.finish().unwrap_err().to_string();
        assert!(err.contains("500"), "{err}");
    }

    #[test]
    fn expected_rows_mismatch_fails_finish() {
        let fx = Fixture::new();
        let mut config = fx.config(3);
        config.expected_rows = Some(3);
        let mut r = Restorer::new(
            groups(vec![group(
                100,
                "G",
                vec![cell(0, (0, 0)), cell(1, (0, 0))],
            )]),
            config,
        )
        .unwrap();
        let mut v = variant(100, &["G"], &[(-1, -1), (-1, -1), (0, 0)], &[BOTH, BOTH, 0]);
        r.apply(&mut v).unwrap();
        let err = r.finish().unwrap_err().to_string();
        assert!(err.contains("3") && err.contains("2"), "{err}");
    }

    #[test]
    fn chrom_mismatch_is_error() {
        let fx = Fixture::new();
        let mut config = fx.config(1);
        config.chrom = Some("chr21".to_string());
        let mut r = Restorer::new(groups(vec![]), config).unwrap();
        let err = r
            .apply(&mut variant(100, &["G"], &[(0, 0)], &[0]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("chr21") && err.contains("chr22"), "{err}");
    }

    /// Records are matched to companion rows by position, so a record on another chromosome
    /// must stop the run rather than have its masked cells counted as Missing.
    #[test]
    fn record_on_another_chromosome_after_the_first_is_error() {
        let fx = Fixture::new();
        let mut config = fx.config(1);
        config.chrom = Some("chr22".to_string());
        let mut r = Restorer::new(groups(vec![]), config).unwrap();
        r.apply(&mut variant(100, &["G"], &[(0, 0)], &[0])).unwrap();
        let mut other = variant(50, &["G"], &[(-1, -1)], &[BOTH]);
        other.chrom = "chr23".to_string();
        let err = r.apply(&mut other).unwrap_err().to_string();
        assert!(
            err.contains("chr22") && err.contains("chr23:50"),
            "{err}"
        );
    }

    /// With every companion file empty there is no companion chromosome; the first record's
    /// chromosome is then the only one allowed.
    #[test]
    fn chromosome_change_with_empty_companions_is_error() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        r.apply(&mut variant(100, &["G"], &[(0, 0)], &[0])).unwrap();
        let mut other = variant(50, &["G"], &[(0, 0)], &[0]);
        other.chrom = "chr23".to_string();
        let err = r.apply(&mut other).unwrap_err().to_string();
        assert!(
            err.contains("chr22") && err.contains("chr23:50"),
            "{err}"
        );
    }

    #[test]
    fn missing_rnc_vector_is_error() {
        let fx = Fixture::new();
        let mut r = fx.restorer(vec![], 1);
        let mut v = variant(100, &["G"], &[(0, 0)], &[0]);
        v.rnc_empty = None;
        assert!(r.apply(&mut v).is_err());
    }
}
