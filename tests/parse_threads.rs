//! `--parse-threads`: parsing on several threads gives the same outputs as one thread.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use tempfile::tempdir;

fn repo_file(rel: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(rel)
        .to_str()
        .unwrap()
        .to_owned()
}

fn run(args: &[&str], out_dir: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
        .args(args)
        .arg("-o")
        .arg(out_dir)
        .output()
        .expect("failed to run gcad_vcf_qc_rust")
}

/// Every output file of a run except the log and the VCF index, by name. The VCF is compared as
/// text without its command-line header line (which names the thread count and the output
/// directory); the index points into the compressed bytes, which shift with that line.
fn outputs(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = BTreeMap::new();
    for entry in fs::read_dir(dir).unwrap() {
        let path: PathBuf = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        if name == "run.log" || name.ends_with(".csi") || !path.is_file() {
            continue;
        }
        let raw = fs::read(&path).unwrap();
        let bytes = if name.ends_with(".gz") {
            let mut text = String::new();
            flate2::read::MultiGzDecoder::new(&raw[..]).read_to_string(&mut text).unwrap();
            let kept: Vec<&str> = text
                .lines()
                .filter(|line| !line.starts_with("##gcad_vcf_qc_rust_CommandLine="))
                .collect();
            assert!(kept.len() + 1 == text.lines().count(), "{name}: no command-line header line");
            kept.join("\n").into_bytes()
        } else {
            raw
        };
        files.insert(name, bytes);
    }
    files
}

/// Runs `args` with `--parse-threads 1` and `--parse-threads 4`; returns both runs' outputs.
fn outputs_by_threads(args: &[&str]) -> [BTreeMap<String, Vec<u8>>; 2] {
    ["1", "4"].map(|threads| {
        let out = tempdir().unwrap();
        let mut all = args.to_vec();
        all.extend_from_slice(&["--parse-threads", threads, "--log-info"]);
        let output = run(&all, out.path());
        assert!(
            output.status.success(),
            "run with --parse-threads {threads} failed:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let log = fs::read_to_string(out.path().join("run.log")).unwrap();
        assert!(log.contains(&format!("Parse threads: {threads}")), "{log}");
        outputs(out.path())
    })
}

fn assert_same(runs: [BTreeMap<String, Vec<u8>>; 2], expected_files: &[&str]) {
    let [one, four] = runs;
    for name in expected_files {
        let data = one.get(*name).unwrap_or_else(|| panic!("no {name}; files: {:?}", one.keys()));
        assert!(!data.is_empty(), "{name} is empty");
    }
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        four.keys().collect::<Vec<_>>(),
        "the runs wrote different files"
    );
    for (name, data) in &one {
        assert!(*data == four[name], "{name} differs between 1 and 4 parse threads");
    }
}

#[test]
fn cli_parse_threads_outputs_match_single_thread() {
    // a masked varoco export with its companion qc.parquet files (found next to the VCF)
    let masked = repo_file("tests/data/varoco/masked.vcf.gz");
    let masked_fam = repo_file("tests/data/varoco/pedigree.fam");
    let runs = outputs_by_threads(&[
        "--vcf", &masked, "--flash", "--fam-file", &masked_fam, "--no-output-vcf",
    ]);
    assert_same(
        runs,
        &["summary.snv.tsv", "summary.by-sample.tsv", "qc_parquet_unexplained.tsv"],
    );

    // a plain VCF, with the masked VCF written (each record's raw samples pass through)
    let vcf = repo_file("test_data/comprehensive_test.vcf.gz");
    let fam = repo_file("test_data/comprehensive_test.fam");
    let runs = outputs_by_threads(&["--vcf", &vcf, "--flash", "--fam-file", &fam]);
    assert_same(runs, &["summary.snv.tsv", "summary.by-sample.tsv", "masked.vcf.gz"]);
}

#[test]
fn cli_parse_threads_zero_is_error() {
    let out = tempdir().unwrap();
    let vcf = repo_file("test_data/comprehensive_test.vcf.gz");
    let output = run(&["--vcf", &vcf, "--flash", "--parse-threads", "0"], out.path());
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--parse-threads"), "{stderr}");
    assert!(stderr.contains("at least 1"), "{stderr}");
}
