//! End-to-end equivalence tests for varoco-masked exports.
//!
//! A masked export read together with its companion `qc.parquet` files must produce the same
//! QC summaries as the unmasked export of the same data.

use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use tempfile::{tempdir, TempDir};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/varoco")
        .join(name)
}

fn run(args: &[&str], out_dir: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
        .args(args)
        .arg("--no-output-vcf")
        .arg("-o")
        .arg(out_dir)
        .output()
        .expect("failed to run gcad_vcf_qc_rust")
}

fn run_ok(args: &[&str], out_dir: &Path) {
    let output = run(args, out_dir);
    assert!(
        output.status.success(),
        "run failed: {:?}\nstdout:\n{}\nstderr:\n{}",
        args,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn suffix(region: Option<&str>) -> String {
    match region {
        Some(r) => format!(".{}", r.replace([':', '-'], "_")),
        None => String::new(),
    }
}

fn assert_same_outputs(a: &Path, b: &Path, region: Option<&str>) {
    let sfx = suffix(region);
    for stem in ["summary.snv", "summary.by-sample"] {
        let name = format!("{stem}{sfx}.tsv");
        let left = fs::read(a.join(&name)).unwrap_or_else(|e| panic!("missing {name} in a: {e}"));
        let right = fs::read(b.join(&name)).unwrap_or_else(|e| panic!("missing {name} in b: {e}"));
        assert!(!left.is_empty(), "{name} is empty");
        assert!(left == right, "{name} differs between unmasked and masked runs");
    }
    let mendelian = format!("mendelian_errors{sfx}.tsv");
    let (ma, mb) = (a.join(&mendelian), b.join(&mendelian));
    assert_eq!(
        ma.exists(),
        mb.exists(),
        "{mendelian} exists on only one side"
    );
    if ma.exists() {
        assert_eq!(fs::read_to_string(&ma).unwrap(), fs::read_to_string(&mb).unwrap(), "{mendelian} differs");
    }
}

fn s(p: &Path) -> String {
    p.to_str().unwrap().to_owned()
}

/// Runs the unmasked and the masked VCF with the same extra arguments and compares outputs.
fn compare(masked: &str, extra: &[&str], masked_extra: &[&str], region: Option<&str>) -> (TempDir, TempDir) {
    let unmasked_dir = tempdir().unwrap();
    let masked_dir = tempdir().unwrap();
    let unmasked_vcf = s(&fixture("unmasked.vcf.gz"));
    let masked_vcf = s(&fixture(masked));

    let mut a: Vec<&str> = vec!["--vcf", &unmasked_vcf];
    a.extend_from_slice(extra);
    run_ok(&a, unmasked_dir.path());

    let mut b: Vec<&str> = vec!["--vcf", &masked_vcf];
    b.extend_from_slice(extra);
    b.extend_from_slice(masked_extra);
    run_ok(&b, masked_dir.path());

    assert_same_outputs(unmasked_dir.path(), masked_dir.path(), region);
    (unmasked_dir, masked_dir)
}

fn fam() -> String {
    s(&fixture("pedigree.fam"))
}

#[test]
fn equivalent_flash() {
    let fam = fam();
    compare("masked.vcf.gz", &["--flash", "--fam-file", &fam], &[], None);
}

/// Runs the masked fixture with `extra` and `--log-info`, and returns its run.log.
fn masked_run_log(extra: &[&str]) -> String {
    let out = tempdir().unwrap();
    let vcf = s(&fixture("masked.vcf.gz"));
    let mut args = vec!["--vcf", vcf.as_str(), "--log-info"];
    args.extend_from_slice(extra);
    run_ok(&args, out.path());
    fs::read_to_string(out.path().join("run.log")).unwrap()
}

/// From v0.5.0 `--flash` always reads in a background thread (only that reader reports the time
/// the main thread waited for lines).
#[test]
fn flash_reads_in_a_background_thread() {
    let log = masked_run_log(&["--flash"]);
    assert!(log.contains("Consumer wait time"), "{log}");
    assert!(!log.contains("--parallel-io"), "{log}");
}

/// `--parallel-io` is still accepted, so existing commands keep working, and only notes that it
/// is no longer needed.
#[test]
fn parallel_io_is_accepted_and_notes_it_is_no_longer_needed() {
    let log = masked_run_log(&["--flash", "--parallel-io"]);
    assert!(log.contains("--parallel-io is no longer needed"), "{log}");
    assert!(log.contains("Consumer wait time"), "{log}");
}

/// A masked run times the restore, the wait for the companion stream, the companion reader
/// thread, the setup and freeing each record, instead of leaving them in "Overhead/Other".
#[test]
fn masked_run_reports_restore_and_companion_times() {
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let log = masked_run_log(&["--flash", "--region", region.trim()]);
    for line in [
        "Companion Restore",
        "Record Free",
        "Waited for the companion stream: ",
        "Companion reader: ",
        "Companion setup: ",
        "Region seek: ",
    ] {
        assert!(log.contains(line), "no '{line}' in:\n{log}");
    }
}

#[test]
fn equivalent_flash_parallel() {
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--parallel-io", "--fam-file", &fam],
        &[],
        None,
    );
}

#[test]
fn equivalent_single_companion() {
    let (_, masked_dir) = compare("masked_single.vcf.gz", &["--flash"], &[], None);
    assert!(!masked_dir.path().join("mendelian_errors.tsv").exists());
}

#[test]
fn equivalent_region_across_shard_boundary() {
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let region = region.trim();
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--region", region, "--fam-file", &fam],
        &[],
        Some(region),
    );
}

#[test]
fn equivalent_flash_parallel_region_across_shard_boundary() {
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let region = region.trim();
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--parallel-io", "--region", region, "--fam-file", &fam],
        &[],
        Some(region),
    );
}

#[test]
fn equivalent_flash_parallel_with_sample_list() {
    let list = s(&fixture("keep_subset.txt"));
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--parallel-io", "--sample-list", &list, "--fam-file", &fam],
        &[],
        None,
    );
}

#[test]
fn equivalent_with_sample_list() {
    let list = s(&fixture("keep_subset.txt"));
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--sample-list", &list, "--fam-file", &fam],
        &[],
        None,
    );
}

#[test]
fn equivalent_with_explicit_qc_parquet() {
    let dir = tempdir().unwrap();
    let vcf_dir = tempdir().unwrap();
    // The VCF is copied away from its companions, so discovery cannot find them by name.
    let vcf = vcf_dir.path().join("export.vcf.gz");
    fs::copy(fixture("masked.vcf.gz"), &vcf).unwrap();
    fs::copy(fixture("masked.vcf.gz.csi"), vcf_dir.path().join("export.vcf.gz.csi")).unwrap();
    let mut companions = Vec::new();
    for i in 0..3 {
        let to = dir.path().join(format!("part_{i}.parquet"));
        fs::copy(fixture(&format!("masked.vcf.gz.shard_{i}.qc.parquet")), &to).unwrap();
        companions.push(s(&to));
    }

    let unmasked_dir = tempdir().unwrap();
    let masked_dir = tempdir().unwrap();
    let unmasked_vcf = s(&fixture("unmasked.vcf.gz"));
    let fam = fam();
    run_ok(
        &["--vcf", &unmasked_vcf, "--flash", "--fam-file", &fam],
        unmasked_dir.path(),
    );
    let vcf = s(&vcf);
    let mut args: Vec<&str> = vec!["--vcf", &vcf, "--flash", "--fam-file", &fam];
    for c in &companions {
        args.push("--qc-parquet");
        args.push(c);
    }
    run_ok(&args, masked_dir.path());
    assert_same_outputs(unmasked_dir.path(), masked_dir.path(), None);
}

#[test]
fn equivalent_with_sample_map() {
    let map = s(&fixture("sample_map.parquet"));
    let fam = fam();
    compare(
        "masked.vcf.gz",
        &["--flash", "--fam-file", &fam],
        &["--sample-map", &map],
        None,
    );
}

#[test]
fn clean_run_writes_header_only_unexplained_file() {
    let (_, masked_dir) = compare("masked.vcf.gz", &["--flash"], &[], None);
    let text = fs::read_to_string(masked_dir.path().join("qc_parquet_unexplained.tsv")).unwrap();
    assert_eq!(text.lines().count(), 1, "unexpected unexplained rows:\n{text}");
}

// ---------------------------------------------------------------------------------------------
// Negative cases: every one must stop with a specific message, never silently produce output.
// ---------------------------------------------------------------------------------------------

/// Runs `args` expecting a non-zero exit; returns stderr.
fn run_fail(args: &[&str]) -> String {
    let out_dir = tempdir().unwrap();
    let output = run(args, out_dir.path());
    assert!(
        !output.status.success(),
        "expected failure but run succeeded: {:?}\nstderr:\n{}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn assert_stderr_contains(stderr: &str, needle: &str) {
    assert!(
        stderr.contains(needle),
        "stderr does not contain {needle:?}:\n{stderr}"
    );
}

/// Copies masked.vcf.gz (+ index) and the listed shards into a fresh tempdir.
fn masked_copy_with_shards(shards: &[usize]) -> (TempDir, String) {
    let dir = tempdir().unwrap();
    fs::copy(fixture("masked.vcf.gz"), dir.path().join("masked.vcf.gz")).unwrap();
    fs::copy(fixture("masked.vcf.gz.csi"), dir.path().join("masked.vcf.gz.csi")).unwrap();
    for i in shards {
        let name = format!("masked.vcf.gz.shard_{i}.qc.parquet");
        fs::copy(fixture(&name), dir.path().join(&name)).unwrap();
    }
    let vcf = s(&dir.path().join("masked.vcf.gz"));
    (dir, vcf)
}

#[test]
fn missing_middle_shard_fails() {
    let (_dir, vcf) = masked_copy_with_shards(&[0, 2]);
    let stderr = run_fail(&["--vcf", &vcf, "--flash"]);
    assert_stderr_contains(&stderr, "shard_1");
}

#[test]
fn missing_last_shard_fails() {
    let (_dir, vcf) = masked_copy_with_shards(&[0, 1]);
    let stderr = run_fail(&["--vcf", &vcf, "--flash"]);
    assert_stderr_contains(&stderr, "missing or truncated");
}

/// A sample list holding the first `n` samples of keep_subset.txt.
fn small_sample_list(dir: &Path, n: usize) -> String {
    let text = fs::read_to_string(fixture("keep_subset.txt")).unwrap();
    let head: Vec<&str> = text.lines().take(n).collect();
    let path = dir.join("small_list.txt");
    fs::write(&path, head.join("\n") + "\n").unwrap();
    s(&path)
}

#[test]
fn missing_last_shard_fails_with_small_sample_subset() {
    // With few samples the 100-consecutive-sites stop never fires; the cells past the last
    // companion row must still be caught.
    let (dir, vcf) = masked_copy_with_shards(&[0, 1]);
    let list = small_sample_list(dir.path(), 3);
    for extra in [&["--flash"][..], &["--flash", "--parallel-io"][..]] {
        let mut args = vec!["--vcf", vcf.as_str(), "--sample-list", list.as_str()];
        args.extend_from_slice(extra);
        let stderr = run_fail(&args);
        assert_stderr_contains(&stderr, "shard");
        assert_stderr_contains(&stderr, "companion files end at");
        assert_stderr_contains(&stderr, "qc_parquet_unexplained.tsv");
    }
}

#[test]
fn other_contig_companion_fails() {
    let vcf = s(&fixture("masked.vcf.gz"));
    let wrong = s(&fixture("wrong_chrom/masked.vcf.gz.shard_0.qc.parquet"));
    let stderr = run_fail(&["--vcf", &vcf, "--flash", "--qc-parquet", &wrong]);
    assert_stderr_contains(&stderr, "chr20");
}

#[test]
fn wrong_sample_map_fails() {
    let vcf = s(&fixture("masked.vcf.gz"));
    let map = s(&fixture("sample_map_shuffled.parquet"));
    let stderr = run_fail(&["--vcf", &vcf, "--flash", "--sample-map", &map]);
    assert_stderr_contains(&stderr, "not one of the VCF's samples");
}

#[test]
fn min_dp_below_varoco_fails() {
    let vcf = s(&fixture("masked.vcf.gz"));
    let stderr = run_fail(&["--vcf", &vcf, "--flash", "--min-dp", "5"]);
    assert_stderr_contains(&stderr, "--min-dp");
}

#[test]
fn masked_without_rnc_fails() {
    let dir = tempdir().unwrap();
    for ext in ["", ".csi"] {
        fs::copy(
            fixture(&format!("masked_no_rnc.vcf.gz{ext}")),
            dir.path().join(format!("masked_no_rnc.vcf.gz{ext}")),
        )
        .unwrap();
    }
    for i in 0..3 {
        fs::copy(
            fixture(&format!("masked.vcf.gz.shard_{i}.qc.parquet")),
            dir.path().join(format!("masked_no_rnc.vcf.gz.shard_{i}.qc.parquet")),
        )
        .unwrap();
    }
    let vcf = s(&dir.path().join("masked_no_rnc.vcf.gz"));
    let stderr = run_fail(&["--vcf", &vcf, "--flash"]);
    assert_stderr_contains(&stderr, "RNC");
}

#[test]
fn masked_through_htslib_fails() {
    let vcf = s(&fixture("masked.vcf.gz"));
    let stderr = run_fail(&["--vcf", &vcf]);
    assert_stderr_contains(&stderr, "--flash");
    assert_stderr_contains(&stderr, "varoco");
}

#[test]
fn masked_through_htslib_region_fails() {
    let vcf = s(&fixture("masked.vcf.gz"));
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let stderr = run_fail(&["--vcf", &vcf, "--region", region.trim()]);
    assert_stderr_contains(&stderr, "--flash");
}

#[test]
fn masked_sav_fails() {
    // masked.sav was made with `sav import` from the masked fixture and keeps its headers.
    let sav = s(&fixture("masked.sav"));
    let stderr = run_fail(&["--sav", &sav]);
    assert_stderr_contains(&stderr, "--flash");
    assert_stderr_contains(&stderr, "varoco");
}

#[test]
fn unmasked_sav_still_runs() {
    let sav = s(&fixture("unmasked.sav"));
    let out_dir = tempdir().unwrap();
    run_ok(&["--sav", &sav], out_dir.path());
    assert!(out_dir.path().join("summary.snv.tsv").exists());
}

#[test]
fn qc_parquet_with_unmasked_vcf_fails() {
    let vcf = s(&fixture("unmasked.vcf.gz"));
    let companion = s(&fixture("masked_single.vcf.gz.qc.parquet"));
    let stderr = run_fail(&["--vcf", &vcf, "--flash", "--qc-parquet", &companion]);
    assert_stderr_contains(&stderr, "not a varoco-masked export");
}

/// A masked VCF that goes on to a second chromosome. The companions cover one chromosome and
/// rows are matched to records by position, so the run must stop at the first record on the
/// other chromosome instead of counting its masked cells as Missing.
#[test]
fn masked_vcf_spanning_two_chromosomes_fails() {
    let mut text = String::new();
    noodles_bgzf::io::Reader::new(fs::File::open(fixture("masked.vcf.gz")).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let (header, records): (Vec<&str>, Vec<&str>) = text.lines().partition(|l| l.starts_with('#'));
    assert!(records.iter().all(|r| r.starts_with("chr19\t")), "fixture is chr19 only");
    let mut two = String::new();
    for line in &header {
        if line.starts_with("#CHROM") {
            two.push_str("##contig=<ID=chr20>\n");
        }
        two.push_str(line);
        two.push('\n');
    }
    for line in &records {
        two.push_str(line);
        two.push('\n');
    }
    // The first 50 sites again, on chr20: every one of them has masked cells.
    for line in records.iter().take(50) {
        two.push_str(&line.replacen("chr19\t", "chr20\t", 1));
        two.push('\n');
    }

    let dir = tempdir().unwrap();
    let vcf = dir.path().join("two_chromosomes.vcf.gz");
    let mut writer = noodles_bgzf::io::Writer::new(fs::File::create(&vcf).unwrap());
    writer.write_all(two.as_bytes()).unwrap();
    writer.finish().unwrap();

    let vcf = s(&vcf);
    let shards: Vec<String> = (0..3)
        .map(|i| s(&fixture(&format!("masked.vcf.gz.shard_{i}.qc.parquet"))))
        .collect();
    let mut args = vec!["--vcf", vcf.as_str(), "--flash"];
    for shard in &shards {
        args.extend(["--qc-parquet", shard.as_str()]);
    }
    let stderr = run_fail(&args);
    assert_stderr_contains(&stderr, "chromosome chr19");
    assert_stderr_contains(&stderr, "is on chr20");
}

/// A companion file with varoco's columns and thresholds but no rows.
fn write_empty_companion(path: &Path) {
    use arrow_schema::{DataType, Field, Schema};
    use parquet::arrow::ArrowWriter;
    use parquet::file::metadata::KeyValue;
    use parquet::file::properties::WriterProperties;
    use std::sync::Arc;

    let schema = Arc::new(Schema::new(vec![
        Field::new("chrom", DataType::Utf8, false),
        Field::new("pos", DataType::UInt32, false),
        Field::new("ref", DataType::Utf8, false),
        Field::new("alt", DataType::Utf8, false),
        Field::new("sample_idx", DataType::UInt32, false),
        Field::new("gt_before", DataType::Utf8, false),
        Field::new("fail_dp", DataType::Boolean, false),
        Field::new("fail_gq", DataType::Boolean, false),
    ]));
    let kv = |k: &str, v: &str| KeyValue::new(k.to_string(), v.to_string());
    let props = WriterProperties::builder()
        .set_key_value_metadata(Some(vec![
            kv("varoco.version", "0.4.0 (test)"),
            kv("varoco.qc.min_dp", "10"),
            kv("varoco.qc.min_gq", "20"),
        ]))
        .build();
    let writer = ArrowWriter::try_new(fs::File::create(path).unwrap(), schema, Some(props)).unwrap();
    writer.close().unwrap();
}

/// With only empty companion files, no masked cell can be restored: the first one stops the
/// run instead of being counted as Missing.
#[test]
fn masked_vcf_with_empty_companions_fails() {
    let dir = tempdir().unwrap();
    let empty = dir.path().join("empty.qc.parquet");
    write_empty_companion(&empty);
    let vcf = s(&fixture("masked.vcf.gz"));
    let map = s(&fixture("sample_map.parquet"));
    let stderr = run_fail(&[
        "--vcf",
        &vcf,
        "--flash",
        "--qc-parquet",
        &s(&empty),
        "--sample-map",
        &map,
    ]);
    assert_stderr_contains(&stderr, "companion files have no rows");
    assert_stderr_contains(&stderr, "qc_parquet_unexplained.tsv");
}
