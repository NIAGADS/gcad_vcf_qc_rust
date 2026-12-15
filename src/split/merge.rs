//! `merge`: combine the outputs of a plan's jobs into the files a single run would write.
//!
//! Every job (a `--region` run over one companion shard's span) leaves its outputs in
//! `<parts>/<job>/`. The merge validates the parts against the plan, then writes the same files a
//! single run over the plan's span writes: `summary.snv`, `mendelian_errors` and
//! `qc_parquet_unexplained` are the parts' rows in plan order under one header; `summary.by-sample`
//! sums each sample's counts over the parts and goes through the existing writer, so the derived
//! columns are recomputed exactly as a single run computes them. Nothing reaches `-o` unless every
//! check passes: files are staged under temporary names in `-o` and renamed at the end.

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};

use super::plan::Plan;
use crate::tsv_io::write_sample_summary_with_sex;
use crate::types::SampleStats;

const SNV: &str = "summary.snv";
const BY_SAMPLE: &str = "summary.by-sample";
const MENDELIAN: &str = "mendelian_errors";
const UNEXPLAINED: &str = "qc_parquet_unexplained";

/// What a merge wrote.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MergeSummary {
    pub parts: usize,
    pub snv_rows: u64,
    pub samples: usize,
    pub mendelian_rows: Option<u64>,
    pub unexplained_rows: Option<u64>,
}

/// One job of the plan and where its outputs are.
struct Part {
    label: String,
    region: String,
    start: u64,
    end: u64,
    suffix: String,
    dir: PathBuf,
}

impl Part {
    fn file(&self, kind: &str) -> PathBuf {
        self.dir.join(format!("{kind}.{}.tsv", self.suffix))
    }

    /// `job 001 (chr19:10-20)`, for error messages.
    fn name(&self) -> String {
        format!("job {} ({})", self.label, self.region)
    }
}

/// One parsed `summary.by-sample` row.
#[derive(Debug, Clone)]
pub struct SampleRow {
    pub stats: SampleStats,
    pub sex: u8,
}

/// Column count of `summary.by-sample` (see `write_sample_summary_with_sex`).
const BY_SAMPLE_COLUMNS: usize = 35;

/// Parses a `summary.by-sample` data line back into counts. The derived columns (mean depth,
/// HetHom, TiTv) are not read: they are recomputed from the counts when written.
fn parse_by_sample_line(line: &str) -> Result<SampleRow> {
    let f: Vec<&str> = line.split('\t').collect();
    ensure!(
        f.len() == BY_SAMPLE_COLUMNS,
        "expected {BY_SAMPLE_COLUMNS} tab-separated columns, found {}",
        f.len()
    );
    let u = |i: usize| -> Result<u32> {
        f[i].parse().with_context(|| format!("column {} is not a count: {:?}", i + 1, f[i]))
    };
    let d = |i: usize| -> Result<i64> {
        f[i].parse().with_context(|| format!("column {} is not an integer: {:?}", i + 1, f[i]))
    };
    let sex: u8 = f[1].parse().with_context(|| format!("Sex is not a number: {:?}", f[1]))?;
    let mut s = SampleStats::new(f[0].to_string());
    s.total_nrr_bi = u(2)?;
    s.total_nra_bi = u(3)?;
    s.total_naa_bi = u(4)?;
    s.missing_bi = u(5)?;
    s.set_missing_bi = u(6)?;
    s.ind_depth_sum_bi = d(7)?;
    s.total_nrr_multi = u(9)?;
    s.total_nra_multi = u(10)?;
    s.total_naa_multi = u(11)?;
    s.missing_multi = u(12)?;
    s.set_missing_multi = u(13)?;
    s.ind_depth_sum_multi = d(14)?;
    s.singleton_bi = u(16)?;
    s.private_doubleton_bi = u(17)?;
    s.doubleton_bi = u(18)?;
    s.singleton_multi = u(19)?;
    s.private_doubleton_multi = u(20)?;
    s.doubleton_multi = u(21)?;
    s.ti_bi = u(24)?;
    s.tv_bi = u(25)?;
    s.ti_multi = u(27)?;
    s.tv_multi = u(28)?;
    s.mend_errors_vp1 = u(30)?;
    s.mend_errors_vp2 = u(31)?;
    s.mend_pairs = u(32)?;
    s.non_missing_indels_bi = u(33)?;
    s.non_missing_indels_multi = u(34)?;
    Ok(SampleRow { stats: s, sex })
}

/// `into += from` for every stored count; a count that no longer fits its type is an error.
fn add_stats(into: &mut SampleStats, from: &SampleStats) -> Result<()> {
    macro_rules! add {
        ($($field:ident),* $(,)?) => {$(
            into.$field = into.$field.checked_add(from.$field).with_context(|| {
                format!("{} overflows for sample {}", stringify!($field), into.sample_id)
            })?;
        )*};
    }
    add!(
        total_nrr_bi, total_nra_bi, total_naa_bi, missing_bi, set_missing_bi, ind_depth_sum_bi,
        total_nrr_multi, total_nra_multi, total_naa_multi, missing_multi, set_missing_multi,
        ind_depth_sum_multi, singleton_bi, private_doubleton_bi, doubleton_bi, singleton_multi,
        private_doubleton_multi, doubleton_multi, ti_bi, tv_bi, ti_multi, tv_multi,
        non_missing_indels_bi, non_missing_indels_multi, mend_pairs, mend_errors_vp1,
        mend_errors_vp2,
    );
    Ok(())
}

/// Regions in plan order must start at the span start, each begin right after the previous one
/// ends, and end at the span end.
fn check_tiling(plan: &Plan, parts: &[Part]) -> Result<()> {
    let first = &parts[0];
    ensure!(
        first.start == plan.span.0,
        "{}: starts at {} but the span {} starts at {}",
        first.name(),
        first.start,
        plan.span_region(),
        plan.span.0
    );
    for pair in parts.windows(2) {
        let (prev, next) = (&pair[0], &pair[1]);
        if next.start > prev.end + 1 {
            bail!("{}: gap after {} (positions {}-{} are in no job)", next.name(), prev.name(), prev.end + 1, next.start - 1);
        }
        if next.start <= prev.end {
            bail!("{}: overlaps {}", next.name(), prev.name());
        }
    }
    let last = &parts[parts.len() - 1];
    ensure!(
        last.end == plan.span.1,
        "{}: ends at {} but the span {} ends at {}",
        last.name(),
        last.end,
        plan.span_region(),
        plan.span.1
    );
    Ok(())
}

fn is_sha256_hex(text: &str) -> bool {
    text.len() == 64 && text.bytes().all(|b| b.is_ascii_hexdigit())
}

/// The `run_conf_sha256` recorded in `<part>/job.ok` (which must also carry `wall_seconds`).
fn read_job_ok(part: &Part) -> Result<String> {
    let path = part.dir.join("job.ok");
    let text = fs::read_to_string(&path)
        .with_context(|| format!("{}: no usable {} (job did not finish?)", part.name(), path.display()))?;
    let mut wall = None;
    let mut hash = None;
    for line in text.lines() {
        match line.split_once('=') {
            Some(("wall_seconds", v)) => wall = v.trim().parse::<u64>().ok(),
            Some(("run_conf_sha256", v)) => hash = Some(v.trim().to_string()),
            _ => {}
        }
    }
    ensure!(wall.is_some(), "{}: {} has no integer wall_seconds=", part.name(), path.display());
    match hash {
        Some(h) if is_sha256_hex(&h) => Ok(h),
        _ => bail!("{}: {} has no run_conf_sha256=<64 hex chars>", part.name(), path.display()),
    }
}

/// `run.conf.sha256` next to the plan, when there is one.
fn read_run_conf_hash(plan_path: &Path) -> Result<Option<String>> {
    let dir = match plan_path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    let path = dir.join("run.conf.sha256");
    if !path.exists() {
        return Ok(None);
    }
    let text = fs::read_to_string(&path).with_context(|| format!("failed to read {}", path.display()))?;
    let hash = text.trim().to_string();
    ensure!(is_sha256_hex(&hash), "{} does not hold a sha256 (64 hex chars)", path.display());
    Ok(Some(hash))
}

/// Files staged under temporary names in `-o`; renamed into place by `commit`, removed on drop
/// otherwise (together with `-o` itself when this run created it and nothing else is in it).
struct Staging {
    out_dir: PathBuf,
    created_dir: bool,
    files: Vec<(PathBuf, PathBuf)>,
}

impl Staging {
    fn new(out_dir: &Path) -> Result<Staging> {
        let created_dir = !out_dir.exists();
        fs::create_dir_all(out_dir)
            .with_context(|| format!("failed to create {}", out_dir.display()))?;
        Ok(Staging { out_dir: out_dir.to_path_buf(), created_dir, files: Vec::new() })
    }

    /// Registers `final_name` and returns the temporary path to write it to.
    fn stage(&mut self, final_name: &str) -> PathBuf {
        let tmp = self.out_dir.join(format!(".merge-tmp.{}.{final_name}", std::process::id()));
        self.files.push((tmp.clone(), self.out_dir.join(final_name)));
        tmp
    }

    fn commit(&mut self) -> Result<()> {
        while let Some((tmp, dest)) = self.files.last().cloned() {
            fs::rename(&tmp, &dest)
                .with_context(|| format!("failed to move {} to {}", tmp.display(), dest.display()))?;
            self.files.pop();
        }
        Ok(())
    }
}

impl Drop for Staging {
    fn drop(&mut self) {
        for (tmp, _) in &self.files {
            let _ = fs::remove_file(tmp);
        }
        if self.created_dir && !self.files.is_empty() {
            let _ = fs::remove_dir(&self.out_dir); // fails (harmlessly) when not empty
        }
    }
}

fn create_writer(path: &Path) -> Result<BufWriter<File>> {
    let file = File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    Ok(BufWriter::with_capacity(1_048_576, file))
}

fn open_reader(part: &Part, path: &Path) -> Result<BufReader<File>> {
    let file = File::open(path)
        .with_context(|| format!("{}: failed to open {}", part.name(), path.display()))?;
    Ok(BufReader::with_capacity(1_048_576, file))
}

/// Reads one `\n`-terminated line (terminator included) into `buf`; `false` at end of file.
fn read_line(part: &Part, path: &Path, reader: &mut impl BufRead, buf: &mut Vec<u8>) -> Result<bool> {
    buf.clear();
    let n = reader
        .read_until(b'\n', buf)
        .with_context(|| format!("{}: failed to read {}", part.name(), path.display()))?;
    if n == 0 {
        return Ok(false);
    }
    ensure!(
        buf.last() == Some(&b'\n'),
        "{}: {} ends in a partial line (truncated?)",
        part.name(),
        path.display()
    );
    Ok(true)
}

/// Writes `kind`'s header (identical in every part) once, then every part's rows in plan order.
/// `check_row(part, row_number, row)` may reject a row. Returns the number of rows.
fn concat_rows(
    kind: &str,
    parts: &[Part],
    out: &mut impl Write,
    mut check_row: impl FnMut(&Part, u64, &[u8]) -> Result<()>,
) -> Result<u64> {
    let mut header: Option<(Vec<u8>, String)> = None;
    let mut rows = 0u64;
    let mut buf = Vec::new();
    for part in parts {
        let path = part.file(kind);
        let mut reader = open_reader(part, &path)?;
        ensure!(
            read_line(part, &path, &mut reader, &mut buf)?,
            "{}: {} is empty (no header line)",
            part.name(),
            path.display()
        );
        match &header {
            None => {
                out.write_all(&buf)?;
                header = Some((buf.clone(), part.name()));
            }
            Some((first, first_name)) => ensure!(
                *first == buf,
                "{}: {} has a different header than {}'s",
                part.name(),
                path.display(),
                first_name
            ),
        }
        let mut row_number = 0u64;
        while read_line(part, &path, &mut reader, &mut buf)? {
            row_number += 1;
            check_row(part, row_number, &buf[..buf.len() - 1])?;
            out.write_all(&buf)?;
        }
        rows += row_number;
    }
    out.flush()?;
    Ok(rows)
}

/// `summary.snv` rows must lie on the plan's chromosome, inside the part's region.
fn check_snv_row(chrom: &str, part: &Part, row_number: u64, row: &[u8]) -> Result<()> {
    let mut fields = row.split(|&b| b == b'\t');
    let (Some(chr), Some(pos)) = (fields.next(), fields.next()) else {
        bail!("{}: {SNV} row {row_number} has no CHR/POS columns", part.name());
    };
    ensure!(
        chr == chrom.as_bytes(),
        "{}: {SNV} row {row_number} is on {:?}, not {chrom}",
        part.name(),
        String::from_utf8_lossy(chr)
    );
    let pos: u64 = std::str::from_utf8(pos)
        .ok()
        .and_then(|p| p.parse().ok())
        .with_context(|| format!("{}: {SNV} row {row_number} has a bad POS", part.name()))?;
    ensure!(
        (part.start..=part.end).contains(&pos),
        "{}: {SNV} row {row_number} (POS {pos}) is outside the job region",
        part.name()
    );
    Ok(())
}

/// Reads a whole `summary.by-sample` part: its header line and one row per sample.
fn read_by_sample(part: &Part) -> Result<(String, Vec<SampleRow>)> {
    let path = part.file(BY_SAMPLE);
    let mut reader = open_reader(part, &path)?;
    let mut buf = Vec::new();
    ensure!(
        read_line(part, &path, &mut reader, &mut buf)?,
        "{}: {} is empty (no header line)",
        part.name(),
        path.display()
    );
    let header = String::from_utf8(buf.clone())
        .with_context(|| format!("{}: {} header is not UTF-8", part.name(), path.display()))?;
    let mut rows = Vec::new();
    while read_line(part, &path, &mut reader, &mut buf)? {
        let line = std::str::from_utf8(&buf[..buf.len() - 1])
            .with_context(|| format!("{}: {} has a non-UTF-8 line", part.name(), path.display()))?;
        rows.push(parse_by_sample_line(line).with_context(|| {
            format!("{}: {} line {}", part.name(), path.display(), rows.len() + 2)
        })?);
    }
    Ok((header, rows))
}

/// Sums the parts' per-sample counts; returns the header, the totals and the Sex per sample.
fn sum_by_sample(parts: &[Part]) -> Result<(Vec<SampleStats>, Vec<u8>)> {
    let (first_header, base) = read_by_sample(&parts[0])?;
    let mut totals: Vec<SampleStats> = base.iter().map(|r| r.stats.clone()).collect();
    let sexes: Vec<u8> = base.iter().map(|r| r.sex).collect();
    for part in &parts[1..] {
        let (header, rows) = read_by_sample(part)?;
        ensure!(
            header == first_header,
            "{}: {} has a different header than {}'s",
            part.name(),
            part.file(BY_SAMPLE).display(),
            parts[0].name()
        );
        ensure!(
            rows.len() == totals.len(),
            "{}: {BY_SAMPLE} lists {} samples but {} lists {}",
            part.name(),
            rows.len(),
            parts[0].name(),
            totals.len()
        );
        for (i, row) in rows.iter().enumerate() {
            ensure!(
                row.stats.sample_id == totals[i].sample_id,
                "{}: {BY_SAMPLE} sample {:?} where {} has {:?} (different sample sets)",
                part.name(),
                row.stats.sample_id,
                parts[0].name(),
                totals[i].sample_id
            );
            ensure!(
                row.sex == sexes[i],
                "{}: sample {} has Sex {} but {} has {}",
                part.name(),
                row.stats.sample_id,
                row.sex,
                parts[0].name(),
                sexes[i]
            );
            add_stats(&mut totals[i], &row.stats)
                .with_context(|| format!("{}: summing {BY_SAMPLE}", part.name()))?;
        }
    }
    Ok((totals, sexes))
}

/// Locates the parts, checks `job.ok` and the file set; returns the parts and, per optional kind,
/// whether every part has it.
fn locate_parts(
    plan: &Plan,
    plan_path: &Path,
    parts_dir: &Path,
) -> Result<(Vec<Part>, bool, bool)> {
    let parts: Vec<Part> = plan
        .jobs
        .iter()
        .map(|job| {
            let region = plan.region(job);
            let label = plan.job_label(job);
            Part {
                suffix: region.replace([':', '-'], "_"),
                dir: parts_dir.join(&label),
                label,
                region,
                start: job.start,
                end: job.end,
            }
        })
        .collect();
    check_tiling(plan, &parts)?;

    let run_conf = read_run_conf_hash(plan_path)?;
    let mut reference: Option<(String, String)> = None; // (hash, where it came from)
    if let Some(h) = run_conf {
        reference = Some((h, "run.conf.sha256".to_string()));
    }
    for part in &parts {
        let hash = read_job_ok(part)?;
        match &reference {
            None => reference = Some((hash, part.name())),
            Some((expected, source)) => ensure!(
                *expected == hash,
                "{}: run_conf_sha256 {hash} differs from {source}'s {expected}: the part was made \
                 with a different run.conf",
                part.name()
            ),
        }
    }

    for part in &parts {
        for kind in [SNV, BY_SAMPLE] {
            let path = part.file(kind);
            ensure!(path.is_file(), "{}: missing {}", part.name(), path.display());
        }
    }
    let optional = |kind: &str| -> Result<bool> {
        let first = parts[0].file(kind).is_file();
        for part in &parts[1..] {
            let path = part.file(kind);
            if path.is_file() != first {
                bail!(
                    "{}: {} is {} but {} {} it (optional outputs must be in all parts or none)",
                    part.name(),
                    path.display(),
                    if first { "missing" } else { "present" },
                    parts[0].name(),
                    if first { "has" } else { "has no" },
                );
            }
        }
        Ok(first)
    };
    let mendelian = optional(MENDELIAN)?;
    let unexplained = optional(UNEXPLAINED)?;
    Ok((parts, mendelian, unexplained))
}

/// Merges the outputs of `plan_path`'s jobs (in `parts_dir/<job>/`) into `out_dir`.
pub fn merge(plan_path: &Path, parts_dir: &Path, out_dir: &Path) -> Result<MergeSummary> {
    let plan = Plan::read(plan_path)?;
    let (parts, has_mendelian, has_unexplained) = locate_parts(&plan, plan_path, parts_dir)?;

    let suffix = if plan.whole_contig {
        String::new()
    } else {
        format!(".{}", plan.span_region().replace([':', '-'], "_"))
    };
    let final_name = |kind: &str| format!("{kind}{suffix}.tsv");

    let mut staging = Staging::new(out_dir)?;

    let mut out = create_writer(&staging.stage(&final_name(SNV)))?;
    let snv_rows =
        concat_rows(SNV, &parts, &mut out, |p, n, row| check_snv_row(&plan.chrom, p, n, row))?;
    drop(out);

    let mut optional_rows = |kind: &str, present: bool| -> Result<Option<u64>> {
        if !present {
            return Ok(None);
        }
        let mut out = create_writer(&staging.stage(&final_name(kind)))?;
        Ok(Some(concat_rows(kind, &parts, &mut out, |_, _, _| Ok(()))?))
    };
    let mendelian_rows = optional_rows(MENDELIAN, has_mendelian)?;
    let unexplained_rows = optional_rows(UNEXPLAINED, has_unexplained)?;

    let (totals, sexes) = sum_by_sample(&parts)?;
    let sex_of: std::collections::HashMap<&str, u8> =
        totals.iter().map(|s| s.sample_id.as_str()).zip(sexes.iter().copied()).collect();
    let by_sample_tmp = staging.stage(&final_name(BY_SAMPLE));
    write_sample_summary_with_sex(&totals, &by_sample_tmp, &|id| sex_of[id])?;

    staging.commit()?;
    let summary = MergeSummary {
        parts: parts.len(),
        snv_rows,
        samples: totals.len(),
        mendelian_rows,
        unexplained_rows,
    };
    log::info!(
        "Merged {} part(s) into {}: {} snv rows, {} samples, mendelian rows {}, unexplained rows {}",
        summary.parts,
        out_dir.display(),
        summary.snv_rows,
        summary.samples,
        summary.mendelian_rows.map_or("n/a".to_string(), |n| n.to_string()),
        summary.unexplained_rows.map_or("n/a".to_string(), |n| n.to_string()),
    );
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tsv_io::write_sample_summary_with_sex;

    /// The data line the real writer prints for `stats`.
    fn writer_line(stats: &SampleStats, sex: u8) -> String {
        let file = tempfile::NamedTempFile::new().unwrap();
        write_sample_summary_with_sex(std::slice::from_ref(stats), &file.path().to_path_buf(), &|_| sex)
            .unwrap();
        let text = std::fs::read_to_string(file.path()).unwrap();
        text.lines().nth(1).unwrap().to_string()
    }

    fn part_stats(ra: u32, aa: u32, ti: u32, tv: u32, depth: i64) -> SampleStats {
        let mut s = SampleStats::new("S1".to_string());
        s.total_nra_bi = ra;
        s.total_naa_bi = aa;
        s.ti_bi = ti;
        s.tv_bi = tv;
        s.ind_depth_sum_bi = depth;
        s
    }

    fn fully_populated() -> SampleStats {
        let mut s = SampleStats::new("S7".to_string());
        for (n, field) in [
            &mut s.total_nrr_bi, &mut s.total_nra_bi, &mut s.total_naa_bi, &mut s.missing_bi,
            &mut s.set_missing_bi, &mut s.total_nrr_multi, &mut s.total_nra_multi,
            &mut s.total_naa_multi, &mut s.missing_multi, &mut s.set_missing_multi,
            &mut s.singleton_bi, &mut s.private_doubleton_bi, &mut s.doubleton_bi,
            &mut s.singleton_multi, &mut s.private_doubleton_multi, &mut s.doubleton_multi,
            &mut s.ti_bi, &mut s.tv_bi, &mut s.ti_multi, &mut s.tv_multi,
            &mut s.non_missing_indels_bi, &mut s.non_missing_indels_multi, &mut s.mend_pairs,
            &mut s.mend_errors_vp1, &mut s.mend_errors_vp2,
        ]
        .into_iter()
        .enumerate()
        {
            *field = n as u32 * 3 + 4; // distinct values: a swapped column would show
        }
        s.ind_depth_sum_bi = 123_456_789_012;
        s.ind_depth_sum_multi = 987;
        s
    }

    #[test]
    fn sums_counts_and_recomputes_ratios() {
        // Part 1: 5 genotypes (RA 3, AA 2) with depth 50; part 2: 3 genotypes (RA 1, AA 2) with depth 30.
        let a = part_stats(3, 2, 4, 2, 50);
        let b = part_stats(1, 2, 2, 1, 30);
        let mut merged = parse_by_sample_line(&writer_line(&a, 0)).unwrap();
        let second = parse_by_sample_line(&writer_line(&b, 0)).unwrap();
        add_stats(&mut merged.stats, &second.stats).unwrap();

        let mut direct = SampleStats::new("S1".to_string());
        direct.total_nra_bi = 4;
        direct.total_naa_bi = 4;
        direct.ti_bi = 6;
        direct.tv_bi = 3;
        direct.ind_depth_sum_bi = 80;
        let line = writer_line(&merged.stats, merged.sex);
        assert_eq!(line, writer_line(&direct, 0));

        // HetHom 4/4 = 1, TiTv 6/3 = 2, IndMeanDepth 80 / (RR+RA+AA+Set_Missing = 8) = 10;
        // the writer trims trailing zeros ("1.000" prints as "1").
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!((f[22], f[26], f[8]), ("1", "2", "10"));
    }

    #[test]
    fn parse_by_sample_round_trips() {
        let stats = fully_populated();
        let row = parse_by_sample_line(&writer_line(&stats, 0)).unwrap();
        assert_eq!(row.sex, 0);
        assert_eq!(row.stats.sample_id, "S7");
        assert_eq!(format!("{:?}", row.stats), format!("{:?}", stats));
    }

    #[test]
    fn parse_rejects_short_and_non_numeric_rows() {
        assert!(parse_by_sample_line("S1\t1\t2").is_err());
        let line = writer_line(&fully_populated(), 1).replacen("\t", "\tx", 2);
        assert!(parse_by_sample_line(&line).is_err());
    }

    #[test]
    fn add_stats_overflow_is_an_error() {
        let mut a = SampleStats::new("S1".to_string());
        a.ti_bi = u32::MAX;
        let mut b = SampleStats::new("S1".to_string());
        b.ti_bi = 1;
        assert!(add_stats(&mut a, &b).is_err());

        let mut a = SampleStats::new("S1".to_string());
        a.ind_depth_sum_bi = i64::MAX;
        let mut b = SampleStats::new("S1".to_string());
        b.ind_depth_sum_bi = 1;
        assert!(add_stats(&mut a, &b).is_err());
    }
}
