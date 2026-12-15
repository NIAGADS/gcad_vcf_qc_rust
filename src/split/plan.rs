//! Tiling: turn the companion shards' position spans into one `--region` job per shard.

use std::io::Write;
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};

use crate::flash_vcf::TheFlashVcfReaderParallel;
use crate::variant_reader::parse_region_string;
use crate::varoco_qc::{detect, discover, open_companions};

/// Position span of one non-empty companion shard (shards given in shard order).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ShardSpan {
    pub path: PathBuf,
    pub first_pos: u32,
    pub last_pos: u32,
}

/// One region job: positions `start..=end`, plus the companion shards it must read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlanJob {
    pub index: usize,
    pub start: u64,
    pub end: u64,
    pub companions: Vec<PathBuf>,
}

fn overlaps(s: &ShardSpan, start: u64, end: u64) -> bool {
    u64::from(s.first_pos) <= end && u64::from(s.last_pos) >= start
}

/// Split `span` (inclusive 1-based positions) into one job per shard.
///
/// Job `k` starts at shard `k`'s `first_pos` (the first job at the span start) and ends just
/// before the next shard's `first_pos` (the last job at the span end). Ranges are clipped to
/// the span, empty ones dropped, and the survivors renumbered from 0. A job's companions are
/// the shards intersecting its range plus the first shard that starts after it, so a
/// position straddling a shard boundary sees both shards.
pub fn tile(shards: &[ShardSpan], span: (u64, u64)) -> Result<Vec<PlanJob>> {
    let (span_start, span_end) = span;
    if span_start > span_end {
        bail!("invalid span {span_start}-{span_end}");
    }
    if !shards.iter().any(|s| overlaps(s, span_start, span_end)) {
        bail!("no companion rows in {span_start}-{span_end}");
    }

    // Shards entirely outside the span define no job; the first one inside starts at the span start.
    let defining: Vec<&ShardSpan> =
        shards.iter().filter(|s| overlaps(s, span_start, span_end)).collect();
    let mut jobs = Vec::new();
    for (k, shard) in defining.iter().enumerate() {
        let start = if k == 0 { span_start } else { u64::from(shard.first_pos).max(span_start) };
        let end = match defining.get(k + 1) {
            Some(next) => u64::from(next.first_pos).saturating_sub(1).min(span_end),
            None => span_end,
        };
        if start > end {
            continue;
        }
        let mut companions = Vec::new();
        for s in shards {
            if u64::from(s.first_pos) > end {
                companions.push(s.path.clone()); // first shard after the range
                break;
            }
            if overlaps(s, start, end) {
                companions.push(s.path.clone());
            }
        }
        jobs.push(PlanJob { index: jobs.len(), start, end, companions });
    }
    Ok(jobs)
}

/// A job plan: the span of one chromosome tiled into `--region` jobs, plus what a run needs to
/// verify later that parts belong to this plan.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Plan {
    /// Absolute path of the masked VCF.
    pub vcf: PathBuf,
    pub chrom: String,
    /// Inclusive 1-based positions covered by the jobs.
    pub span: (u64, u64),
    /// True when the span is the whole contig (`1..=length`) rather than a `--region`.
    pub whole_contig: bool,
    /// Version string of the binary that wrote the plan.
    pub version: String,
    pub jobs: Vec<PlanJob>,
}

const PLAN_HEADER: &str = "job\tregion\tcompanions";

impl Plan {
    /// `chr:start-end` of one job.
    pub fn region(&self, job: &PlanJob) -> String {
        format!("{}:{}-{}", self.chrom, job.start, job.end)
    }

    /// The zero-padded job id as written in `plan.tsv` (width >= 3); also the part directory name.
    pub fn job_label(&self, job: &PlanJob) -> String {
        let width = self.jobs.len().saturating_sub(1).to_string().len().max(3);
        format!("{:0width$}", job.index)
    }

    /// `chr:start-end` of the whole span.
    pub fn span_region(&self) -> String {
        format!("{}:{}-{}", self.chrom, self.span.0, self.span.1)
    }

    /// Writes `plan.tsv`: four `#key=value` lines, the column header, one row per job.
    pub fn write(&self, w: &mut dyn Write) -> Result<()> {
        writeln!(w, "#vcf={}", self.vcf.display())?;
        writeln!(w, "#span={}", self.span_region())?;
        writeln!(w, "#whole_contig={}", self.whole_contig)?;
        writeln!(w, "#version={}", self.version)?;
        writeln!(w, "{PLAN_HEADER}")?;
        for job in &self.jobs {
            let mut files = Vec::with_capacity(job.companions.len());
            for path in &job.companions {
                let text = path.to_string_lossy();
                ensure!(
                    !text.contains([',', '\t', '\n']),
                    "companion path {text:?} contains a comma, tab or newline, which plan.tsv cannot hold"
                );
                files.push(text.into_owned());
            }
            writeln!(w, "{}\t{}\t{}", self.job_label(job), self.region(job), files.join(","))?;
        }
        Ok(())
    }

    /// Reads a plan written by [`Plan::write`].
    pub fn read(path: &Path) -> Result<Plan> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("failed to read plan {}", path.display()))?;
        Plan::parse(&text).with_context(|| format!("invalid plan {}", path.display()))
    }

    fn parse(text: &str) -> Result<Plan> {
        let mut lines = text.lines();
        let mut meta = |key: &str| -> Result<String> {
            let line = lines.next().with_context(|| format!("missing #{key}= line"))?;
            line.strip_prefix(&format!("#{key}="))
                .map(str::to_owned)
                .with_context(|| format!("expected a #{key}= line, got {line:?}"))
        };
        let vcf = PathBuf::from(meta("vcf")?);
        let span_text = meta("span")?;
        let whole_contig = match meta("whole_contig")?.as_str() {
            "true" => true,
            "false" => false,
            other => bail!("#whole_contig must be true or false, got {other:?}"),
        };
        let version = meta("version")?;
        let (chrom, span_start, span_end) = parse_region_string(&span_text)?;
        ensure!(span_start <= span_end, "invalid span {span_text}");

        ensure!(lines.next() == Some(PLAN_HEADER), "expected the column header {PLAN_HEADER:?}");
        let mut jobs = Vec::new();
        for (row, line) in lines.enumerate() {
            let fields: Vec<&str> = line.split('\t').collect();
            ensure!(fields.len() == 3, "job row {row}: expected 3 tab-separated fields");
            let index: usize =
                fields[0].parse().with_context(|| format!("job row {row}: bad job id {:?}", fields[0]))?;
            ensure!(index == row, "job row {row}: job id {index} is out of sequence");
            let (job_chrom, start, end) = parse_region_string(fields[1])?;
            ensure!(job_chrom == chrom, "job {index}: region {} is not on {chrom}", fields[1]);
            ensure!(start <= end, "job {index}: invalid region {}", fields[1]);
            ensure!(!fields[2].is_empty(), "job {index}: no companions");
            let companions: Vec<PathBuf> = fields[2].split(',').map(PathBuf::from).collect();
            jobs.push(PlanJob { index, start, end, companions });
        }
        ensure!(!jobs.is_empty(), "the plan has no jobs");
        Ok(Plan { vcf, chrom, span: (span_start, span_end), whole_contig, version, jobs })
    }
}

/// ID and `length` of a `##contig=<ID=...,length=L,...>` header line; `None` for any other line.
pub(crate) fn parse_contig_line(line: &[u8]) -> Option<(&str, Option<u64>)> {
    let body = line.strip_prefix(b"##contig=<")?;
    let body = std::str::from_utf8(body).ok()?.trim_end().strip_suffix('>')?;
    let mut id = None;
    let mut length = None;
    for field in body.split(',') {
        match field.split_once('=') {
            Some(("ID", v)) => id = Some(v),
            Some(("length", v)) => length = v.parse::<u64>().ok(),
            _ => {}
        }
    }
    Some((id?, length))
}

/// `length` of `##contig=<ID=<chrom>,length=L,...>` in the header, if present.
fn contig_length(header_lines: &[Vec<u8>], chrom: &str) -> Option<u64> {
    header_lines
        .iter()
        .filter_map(|line| parse_contig_line(line))
        .find_map(|(id, length)| if id == chrom { length } else { None })
}

/// A whole-contig plan trusts the `##contig` length `length`: a shard with rows past it would
/// have those rows outside every job and silently dropped, so refuse such a header.
fn check_within_contig(shards: &[ShardSpan], chrom: &str, length: u64) -> Result<()> {
    for shard in shards {
        ensure!(
            u64::from(shard.last_pos) <= length,
            "{} has rows up to position {}, past the ##contig length {length} of {chrom} in the VCF \
             header; fix the header or pass --region {chrom}:<start>-<end>",
            shard.path.display(),
            shard.last_pos
        );
    }
    Ok(())
}

/// Plans the split of a masked varoco export: reads the VCF header and the companion footers.
///
/// `region` (`chr:start-end`) restricts the span; without it the span is the whole contig, whose
/// length comes from the `##contig` header line. `qc_parquet` is an explicit companion list
/// (empty means discover the companions beside the VCF).
pub fn build_plan(vcf: &Path, region: Option<&str>, qc_parquet: &[PathBuf]) -> Result<Plan> {
    let reader = TheFlashVcfReaderParallel::new(vcf)
        .with_context(|| format!("failed to read the header of {}", vcf.display()))?;
    let header = reader.header_lines();
    let Some(varoco) = detect(&header)? else {
        bail!(
            "split runs need a masked varoco export, but {} has no ##varoco_exportQC header",
            vcf.display()
        );
    };
    let paths = discover(vcf, qc_parquet)?;
    let set = open_companions(&paths, varoco).context("failed to open qc.parquet companions")?;
    let Some(chrom) = set.chrom.clone() else {
        bail!("every companion file is empty: nothing to split");
    };

    let (span, whole_contig) = match region {
        Some(text) => {
            let (region_chrom, start, end) = parse_region_string(text)?;
            ensure!(
                region_chrom == chrom,
                "--region is on {region_chrom} but the companions are on {chrom}"
            );
            ((start, end), false)
        }
        None => {
            let length = contig_length(&header, &chrom).with_context(|| {
                format!(
                    "the VCF header has no ##contig line with a length for {chrom}; pass --region {chrom}:<start>-<end>"
                )
            })?;
            ((1, length), true)
        }
    };

    let mut shards = Vec::new();
    for file in &set.files {
        if let (Some(first_pos), Some(last_pos)) = (file.first_pos, file.last_pos) {
            let path = file
                .path
                .canonicalize()
                .with_context(|| format!("failed to resolve {}", file.path.display()))?;
            shards.push(ShardSpan { path, first_pos, last_pos });
        }
    }
    if whole_contig {
        check_within_contig(&shards, &chrom, span.1)?;
    }
    let jobs = tile(&shards, span)?;
    let vcf = vcf
        .canonicalize()
        .with_context(|| format!("failed to resolve {}", vcf.display()))?;
    Ok(Plan { vcf, chrom, span, whole_contig, version: env!("FULL_VERSION").to_string(), jobs })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn p(name: &str) -> PathBuf {
        PathBuf::from(format!("/c/{name}"))
    }

    fn sp(name: &str, first: u32, last: u32) -> ShardSpan {
        ShardSpan { path: p(name), first_pos: first, last_pos: last }
    }

    #[test]
    fn tiles_whole_span_one_job_per_shard() {
        let s = [sp("0", 100, 200), sp("1", 250, 400), sp("2", 450, 600)];
        let jobs = tile(&s, (1, 1000)).unwrap();
        let ranges: Vec<_> = jobs.iter().map(|j| (j.start, j.end)).collect();
        assert_eq!(ranges, vec![(1, 249), (250, 449), (450, 1000)]);
        assert_eq!(jobs[0].companions, vec![p("0"), p("1")]); // own + next
        assert_eq!(jobs[1].companions, vec![p("1"), p("2")]);
        assert_eq!(jobs[2].companions, vec![p("2")]); // last: no next
        assert_eq!(jobs.iter().map(|j| j.index).collect::<Vec<_>>(), vec![0, 1, 2]);
    }

    #[test]
    fn whole_contig_plan_refuses_rows_past_the_contig_length() {
        let s = [sp("0", 100, 200), sp("1", 250, 1001)];
        let err = check_within_contig(&s, "chr1", 1000).unwrap_err().to_string();
        assert!(err.contains("/c/1") && err.contains("1001") && err.contains("1000"), "{err}");
        assert!(check_within_contig(&s, "chr1", 1001).is_ok());
    }

    #[test]
    fn straddling_position_lists_both_shards() {
        let s = [sp("0", 100, 250), sp("1", 250, 400)]; // pos 250 in both
        let jobs = tile(&s, (1, 1000)).unwrap();
        assert_eq!((jobs[1].start, jobs[1].end), (250, 1000));
        assert_eq!(jobs[1].companions, vec![p("0"), p("1")]);
    }

    #[test]
    fn empty_shards_are_skipped() {
        // callers pass only non-empty shards; a gap in numbering is irrelevant here
        let s = [sp("0", 100, 200), sp("2", 450, 600)];
        assert_eq!(tile(&s, (1, 1000)).unwrap().len(), 2);
    }

    #[test]
    fn region_span_clips_and_drops() {
        let s = [sp("0", 100, 200), sp("1", 250, 400), sp("2", 450, 600)];
        let jobs = tile(&s, (300, 500)).unwrap();
        let ranges: Vec<_> = jobs.iter().map(|j| (j.start, j.end)).collect();
        assert_eq!(ranges, vec![(300, 449), (450, 500)]);
        assert_eq!(jobs[0].companions, vec![p("1"), p("2")]);
        assert_eq!(jobs[0].index, 0); // indices restart at 0
    }

    #[test]
    fn leading_shard_outside_span_defines_no_job() {
        let s = [sp("0", 100, 200), sp("1", 250, 400)];
        let jobs = tile(&s, (220, 500)).unwrap();
        assert_eq!(jobs.len(), 1);
        assert_eq!((jobs[0].start, jobs[0].end), (220, 500));
        assert_eq!(jobs[0].companions, vec![p("1")]);
    }

    #[test]
    fn leading_shard_outside_span_with_gap_defines_no_job() {
        let s = [sp("0", 100, 200), sp("1", 450, 600)];
        let jobs = tile(&s, (300, 500)).unwrap();
        assert_eq!(jobs.len(), 1);
        assert_eq!((jobs[0].start, jobs[0].end), (300, 500));
        assert_eq!(jobs[0].companions, vec![p("1")]);
    }

    #[test]
    fn nothing_in_span_is_error() {
        let s = [sp("0", 100, 200)];
        assert!(tile(&s, (300, 500)).unwrap_err().to_string().contains("no companion rows"));
        assert!(tile(&[], (1, 1000)).is_err());
    }

    fn plan(jobs: usize) -> Plan {
        Plan {
            vcf: PathBuf::from("/data/x.vcf.gz"),
            chrom: "chr19".to_string(),
            span: (1, 1000),
            whole_contig: true,
            version: "0.2.0-abc1234".to_string(),
            jobs: (0..jobs)
                .map(|i| PlanJob {
                    index: i,
                    start: 1 + 10 * i as u64,
                    end: 10 + 10 * i as u64,
                    companions: vec![p(&format!("{i}")), p(&format!("{}", i + 1))],
                })
                .collect(),
        }
    }

    fn written(plan: &Plan) -> String {
        let mut buf = Vec::new();
        plan.write(&mut buf).unwrap();
        String::from_utf8(buf).unwrap()
    }

    #[test]
    fn plan_round_trips() {
        let original = plan(3);
        let text = written(&original);
        assert!(text.starts_with("#vcf=/data/x.vcf.gz\n#span=chr19:1-1000\n#whole_contig=true\n#version=0.2.0-abc1234\njob\tregion\tcompanions\n000\tchr19:1-10\t/c/0,/c/1\n"));
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("plan.tsv");
        std::fs::write(&path, &text).unwrap();
        assert_eq!(Plan::read(&path).unwrap(), original);
    }

    #[test]
    fn job_ids_widen_past_999_jobs() {
        let text = written(&plan(1000));
        assert!(text.contains("\n000\t") && text.contains("\n999\t"));
        let text = written(&plan(1001));
        assert!(text.contains("\n0000\t") && text.contains("\n1000\t"));
    }

    #[test]
    fn read_rejects_out_of_sequence_job_ids() {
        let text = written(&plan(2)).replace("\n001\t", "\n005\t");
        assert!(Plan::parse(&text).unwrap_err().to_string().contains("out of sequence"));
    }

    #[test]
    fn contig_length_is_read_from_the_header() {
        let header = vec![
            b"##fileformat=VCFv4.2".to_vec(),
            b"##contig=<ID=chr1,length=100>".to_vec(),
            b"##contig=<ID=chr19,length=258000000,assembly=x>".to_vec(),
            b"##contig=<ID=chr20>".to_vec(),
        ];
        assert_eq!(contig_length(&header, "chr19"), Some(258_000_000));
        assert_eq!(contig_length(&header, "chr1"), Some(100));
        assert_eq!(contig_length(&header, "chr20"), None);
        assert_eq!(contig_length(&header, "chr2"), None);
    }
}
