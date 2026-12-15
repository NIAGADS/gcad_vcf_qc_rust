//! End-to-end tests for pedigree files with a header row.
//!
//! A header file derived from the committed headerless `pedigree.fam` (columns in another order,
//! plus unrelated columns) must give the same outputs as the headerless file. Derived files are
//! written into a temporary directory at runtime.

use std::fs;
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

fn sorted_lines(path: &Path) -> Vec<String> {
    let mut lines: Vec<String> = fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()))
        .lines()
        .map(str::to_owned)
        .collect();
    lines.sort();
    lines
}

fn s(p: &Path) -> String {
    p.to_str().unwrap().to_owned()
}

/// The rows of `pedigree.fam` as `[sample, family, _, father, mother, sex, _]` fields.
fn legacy_rows() -> Vec<Vec<String>> {
    fs::read_to_string(fixture("pedigree.fam"))
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

/// Writes a header pedigree (columns in a different order, with unrelated columns) derived from
/// `pedigree.fam`. `sex_of` may replace the sex value of a row.
fn write_header_file(dir: &Path, sex_of: impl Fn(usize, &str) -> String) -> PathBuf {
    let mut text = String::from("SUBJID\tsex\tmother\tSampleID\tRound\tADSP_FamID\tfather\n");
    for (i, r) in legacy_rows().iter().enumerate() {
        text.push_str(&format!(
            "S{i}\t{}\t{}\t{}\tR1\t{}\t{}\n",
            sex_of(i, &r[5]),
            r[4],
            r[0],
            r[1],
            r[3]
        ));
    }
    let path = dir.join("pedigree_header.fam");
    fs::write(&path, text).unwrap();
    path
}

/// Runs the legacy and the header pedigree with `extra` arguments and compares the outputs.
fn assert_header_matches_legacy(extra: &[&str]) -> (TempDir, TempDir) {
    let work = tempdir().unwrap();
    let header = s(&write_header_file(work.path(), |_, sex| sex.to_owned()));
    let legacy = s(&fixture("pedigree.fam"));
    let vcf = s(&fixture("masked.vcf.gz"));

    let legacy_dir = tempdir().unwrap();
    let header_dir = tempdir().unwrap();
    for (fam, dir) in [(&legacy, &legacy_dir), (&header, &header_dir)] {
        let mut args: Vec<&str> = vec!["--vcf", &vcf, "--flash", "--fam-file", fam];
        args.extend_from_slice(extra);
        run_ok(&args, dir.path());
    }

    for name in [
        "summary.snv.tsv",
        "summary.by-sample.tsv",
        "qc_parquet_unexplained.tsv",
    ] {
        let a = fs::read(legacy_dir.path().join(name)).unwrap();
        let b = fs::read(header_dir.path().join(name)).unwrap();
        assert!(!a.is_empty(), "{name} is empty");
        assert!(a == b, "{name} differs between legacy and header pedigree");
    }
    let m = "mendelian_errors.tsv";
    let rows = sorted_lines(&legacy_dir.path().join(m));
    assert!(rows.len() > 1, "{m} has no error rows; the test would prove nothing");
    assert_eq!(rows, sorted_lines(&header_dir.path().join(m)), "{m} differs");
    (legacy_dir, header_dir)
}

#[test]
fn header_pedigree_matches_legacy_outputs() {
    assert_header_matches_legacy(&[]);
}

#[test]
fn header_pedigree_matches_legacy_outputs_parallel() {
    assert_header_matches_legacy(&["--parallel-io"]);
}

#[test]
fn bad_sex_in_header_file_fails_run() {
    let work = tempdir().unwrap();
    let fam = s(&write_header_file(work.path(), |i, sex| {
        if i == 0 { "NA".to_owned() } else { sex.to_owned() }
    }));
    let vcf = s(&fixture("masked.vcf.gz"));
    let out_dir = tempdir().unwrap();
    let output = run(&["--vcf", &vcf, "--flash", "--fam-file", &fam], out_dir.path());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "run succeeded; stderr:\n{stderr}");
    assert!(stderr.contains("sex 'NA'"), "stderr does not name the bad value:\n{stderr}");
    assert!(
        !out_dir.path().join("summary.snv.tsv").exists(),
        "summary.snv.tsv was written despite the bad pedigree"
    );
}

#[test]
fn xlsx_pedigree_fails_run() {
    let work = tempdir().unwrap();
    let fam = work.path().join("pedigree.fam");
    fs::write(&fam, b"PK\x03\x04rest of a zip file").unwrap();
    let vcf = s(&fixture("masked.vcf.gz"));
    let out_dir = tempdir().unwrap();
    let output = run(&["--vcf", &vcf, "--flash", "--fam-file", &s(&fam)], out_dir.path());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "run succeeded; stderr:\n{stderr}");
    // The file is not named .xlsx and, without the zip sniff, would fail as "no pedigree rows
    // read"; only the sniff produces this message.
    assert!(
        stderr.contains("looks like an .xlsx"),
        "stderr does not report an .xlsx file:\n{stderr}"
    );
}

#[test]
fn pedigree_with_no_vcf_sample_fails_run() {
    let work = tempdir().unwrap();
    let fam = work.path().join("other_cohort.fam");
    fs::write(&fam, "other1\tF1\t0\t0\t0\t1\nother2\tF1\t0\t0\t0\t0\n").unwrap();
    let vcf = s(&fixture("masked.vcf.gz"));
    let out_dir = tempdir().unwrap();
    let output = run(&["--vcf", &vcf, "--flash", "--fam-file", &s(&fam)], out_dir.path());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "run succeeded; stderr:\n{stderr}");
    assert!(
        stderr.contains("None of the 2 pedigree samples"),
        "stderr does not report the zero match:\n{stderr}"
    );
    assert!(
        !out_dir.path().join("summary.snv.tsv").exists(),
        "summary.snv.tsv was written despite the zero-match pedigree"
    );
}
