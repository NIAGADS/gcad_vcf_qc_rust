//! Integration tests for the split-run subcommands (`split-plan`, `merge`).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use tempfile::{tempdir, TempDir};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/varoco").join(name)
}

fn bin(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
        .args(args)
        .output()
        .expect("failed to run gcad_vcf_qc_rust")
}

fn stdout(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).into_owned()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn split_plan(extra: &[&str]) -> Output {
    let vcf = fixture("masked.vcf.gz");
    let mut args = vec!["split-plan", "--vcf", vcf.to_str().unwrap()];
    args.extend_from_slice(extra);
    bin(&args)
}

fn plan_ok(extra: &[&str]) -> String {
    let output = split_plan(extra);
    assert!(output.status.success(), "split-plan failed:\n{}", stderr(&output));
    stdout(&output)
}

struct Row {
    job: String,
    start: u64,
    end: u64,
    region: String,
    companions: Vec<String>,
}

fn rows(plan: &str) -> Vec<Row> {
    plan.lines()
        .skip_while(|l| l.starts_with('#'))
        .skip(1) // column header
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f.len(), 3, "bad row {line:?}");
            let (_, range) = f[1].split_once(':').unwrap();
            let (s, e) = range.split_once('-').unwrap();
            Row {
                job: f[0].to_string(),
                start: s.parse().unwrap(),
                end: e.parse().unwrap(),
                region: f[1].to_string(),
                companions: f[2].split(',').map(str::to_owned).collect(),
            }
        })
        .collect()
}

fn meta<'a>(plan: &'a str, key: &str) -> &'a str {
    plan.lines()
        .find_map(|l| l.strip_prefix(&format!("#{key}=")))
        .unwrap_or_else(|| panic!("no #{key}= line in\n{plan}"))
}

fn assert_contiguous(rows: &[Row]) {
    for pair in rows.windows(2) {
        assert_eq!(pair[0].end + 1, pair[1].start, "regions not contiguous");
    }
}

#[test]
fn plan_whole_contig_fixture() {
    let plan = plan_ok(&[]);
    assert!(Path::new(meta(&plan, "vcf")).is_absolute());
    assert_eq!(meta(&plan, "span"), "chr19:1-258000000");
    assert_eq!(meta(&plan, "whole_contig"), "true");
    assert!(!meta(&plan, "version").is_empty());

    let rows = rows(&plan);
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0].job, "000");
    assert_eq!(rows[2].job, "002");
    assert!(rows[0].region.starts_with("chr19:1-"));
    assert!(rows[2].region.ends_with("-258000000"));
    assert_contiguous(&rows);
    for row in &rows {
        for c in &row.companions {
            let p = Path::new(c);
            assert!(p.is_absolute() && p.exists(), "companion {c} is not an existing absolute path");
        }
    }
    let names: Vec<Vec<&str>> = rows
        .iter()
        .map(|r| {
            r.companions
                .iter()
                .map(|c| Path::new(c).file_name().unwrap().to_str().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(
        names[0],
        vec!["masked.vcf.gz.shard_0.qc.parquet", "masked.vcf.gz.shard_1.qc.parquet"]
    );
}

#[test]
fn plan_with_region() {
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let region = region.trim();
    let plan = plan_ok(&["--region", region]);
    assert_eq!(meta(&plan, "whole_contig"), "false");
    assert_eq!(meta(&plan, "span"), region);

    let rows = rows(&plan);
    assert!(rows.len() >= 2, "the boundary region should span at least two jobs");
    let (_, range) = region.split_once(':').unwrap();
    let (s, e) = range.split_once('-').unwrap();
    assert_eq!(rows[0].start, s.parse::<u64>().unwrap());
    assert_eq!(rows.last().unwrap().end, e.parse::<u64>().unwrap());
    assert_contiguous(&rows);
}

#[test]
fn plan_writes_to_output_file() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("plan.tsv");
    let output = split_plan(&["-o", path.to_str().unwrap()]);
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(stdout(&output).is_empty());
    assert_eq!(meta(&fs::read_to_string(&path).unwrap(), "whole_contig"), "true");
}

#[test]
fn plan_with_explicit_qc_parquet_uses_exactly_those_files() {
    let shard1 = fixture("masked.vcf.gz.shard_1.qc.parquet");
    let shard2 = fixture("masked.vcf.gz.shard_2.qc.parquet");
    let plan = plan_ok(&[
        "--qc-parquet",
        shard1.to_str().unwrap(),
        "--qc-parquet",
        shard2.to_str().unwrap(),
    ]);
    let rows = rows(&plan);
    assert_eq!(rows.len(), 2);
    for row in &rows {
        for c in &row.companions {
            assert!(!c.ends_with("shard_0.qc.parquet"), "{c}");
        }
    }
}

#[test]
fn plan_region_on_another_chromosome_errors() {
    let output = split_plan(&["--region", "chr1:1-1000"]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("chr19"), "{}", stderr(&output));
}

#[test]
fn plan_unmasked_vcf_errors() {
    let vcf = fixture("unmasked.vcf.gz");
    let output = bin(&["split-plan", "--vcf", vcf.to_str().unwrap()]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("masked varoco export"), "{}", stderr(&output));
}

// ---------------------------------------------------------------------------------------------
// merge
// ---------------------------------------------------------------------------------------------

fn fam() -> PathBuf {
    fixture("pedigree.fam")
}

fn path_str(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// Plans the fixture (`plan_extra`: split-plan args), runs every job as a `--region` run into
/// `<tmp>/parts/<job>/` (`extra`: args for every job) and writes each `job.ok`. Layout:
/// `<tmp>/plan.tsv`, `<tmp>/parts/<job>/...`; merge into `<tmp>/out`.
fn make_parts(plan_extra: &[&str], extra: &[&str]) -> TempDir {
    let tmp = tempdir().unwrap();
    let plan = plan_ok(plan_extra);
    fs::write(tmp.path().join("plan.tsv"), &plan).unwrap();
    let vcf = fixture("masked.vcf.gz");
    let sample_map = fixture("sample_map.parquet");
    for row in rows(&plan) {
        let part = tmp.path().join("parts").join(&row.job);
        fs::create_dir_all(&part).unwrap();
        let mut args = vec![
            "--vcf",
            path_str(&vcf),
            "--region",
            &row.region,
            "--flash",
            "--no-output-vcf",
            "--sample-map",
            path_str(&sample_map),
            "-o",
            path_str(&part),
        ];
        for c in &row.companions {
            args.push("--qc-parquet");
            args.push(c);
        }
        args.extend_from_slice(extra);
        let output = bin(&args);
        assert!(output.status.success(), "job {} failed:\n{}", row.job, stderr(&output));
        fs::write(
            part.join("job.ok"),
            format!("wall_seconds=0\nrun_conf_sha256={}\n", "0".repeat(64)),
        )
        .unwrap();
    }
    tmp
}

fn merge_in(tmp: &TempDir) -> Output {
    bin(&[
        "merge",
        "--plan",
        path_str(&tmp.path().join("plan.tsv")),
        "--parts",
        path_str(&tmp.path().join("parts")),
        "-o",
        path_str(&tmp.path().join("out")),
    ])
}

fn merge_ok(tmp: &TempDir) -> PathBuf {
    let output = merge_in(tmp);
    assert!(output.status.success(), "merge failed:\n{}", stderr(&output));
    tmp.path().join("out")
}

/// A single `--flash` run over the fixture (optionally `--region`) into a fresh directory.
fn single_run(region: Option<&str>, extra: &[&str]) -> TempDir {
    let dir = tempdir().unwrap();
    let vcf = fixture("masked.vcf.gz");
    let sample_map = fixture("sample_map.parquet");
    let mut args = vec![
        "--vcf",
        path_str(&vcf),
        "--flash",
        "--no-output-vcf",
        "--sample-map",
        path_str(&sample_map),
        "-o",
        path_str(dir.path()),
    ];
    if let Some(r) = region {
        args.push("--region");
        args.push(r);
    }
    args.extend_from_slice(extra);
    let output = bin(&args);
    assert!(output.status.success(), "single run failed:\n{}", stderr(&output));
    dir
}

fn read(dir: &Path, name: &str) -> String {
    fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("{}/{name}: {e}", dir.display()))
}

fn assert_same_outputs(merged: &Path, single: &Path, sfx: &str) {
    for kind in ["summary.snv", "summary.by-sample", "qc_parquet_unexplained", "mendelian_errors"] {
        let name = format!("{kind}{sfx}.tsv");
        assert_eq!(read(merged, &name), read(single, &name), "{name} differs");
    }
}

#[test]
fn merge_equals_single_run() {
    let fam = fam();
    let extra = ["--fam-file", path_str(&fam)];
    let parts = make_parts(&[], &extra);
    let merged = merge_ok(&parts);
    let single = single_run(None, &extra);
    assert_same_outputs(&merged, single.path(), "");
    assert!(read(&merged, "summary.snv.tsv").lines().count() > 3);
}

#[test]
fn merge_equals_single_region_run() {
    let fam = fam();
    let extra = ["--fam-file", path_str(&fam)];
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let region = region.trim();
    let parts = make_parts(&["--region", region], &extra);
    let merged = merge_ok(&parts);
    let single = single_run(Some(region), &extra);
    assert_same_outputs(&merged, single.path(), &format!(".{}", region.replace([':', '-'], "_")));
}

/// Every refusal: non-zero exit, stderr contains `needle`, and `-o` holds no file.
fn assert_refused(tmp: &TempDir, needle: &str) {
    let output = merge_in(tmp);
    assert!(!output.status.success(), "merge unexpectedly succeeded");
    assert!(stderr(&output).contains(needle), "stderr lacks {needle:?}:\n{}", stderr(&output));
    let out = tmp.path().join("out");
    let left: Vec<_> = match fs::read_dir(&out) {
        Ok(rd) => rd.map(|e| e.unwrap().file_name()).collect(),
        Err(_) => Vec::new(),
    };
    assert!(left.is_empty(), "files left in -o: {left:?}");
}

fn part(tmp: &TempDir, job: &str, file: &str) -> PathBuf {
    tmp.path().join("parts").join(job).join(file)
}

fn part_file_with_prefix(tmp: &TempDir, job: &str, prefix: &str) -> PathBuf {
    let dir = tmp.path().join("parts").join(job);
    fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .find(|p| p.file_name().unwrap().to_str().unwrap().starts_with(prefix))
        .unwrap_or_else(|| panic!("no {prefix}* in {}", dir.display()))
}

#[test]
fn merge_refuses_part_without_job_ok() {
    let tmp = make_parts(&[], &[]);
    fs::remove_file(part(&tmp, "001", "job.ok")).unwrap();
    assert_refused(&tmp, "001");
}

#[test]
fn merge_refuses_missing_snv_file() {
    let tmp = make_parts(&[], &[]);
    fs::remove_file(part_file_with_prefix(&tmp, "001", "summary.snv.")).unwrap();
    assert_refused(&tmp, "001");
}

#[test]
fn merge_refuses_fingerprint_mismatch() {
    let tmp = make_parts(&[], &[]);
    fs::write(
        part(&tmp, "002", "job.ok"),
        format!("wall_seconds=0\nrun_conf_sha256={}\n", "1".repeat(64)),
    )
    .unwrap();
    assert_refused(&tmp, "002");
}

#[test]
fn merge_refuses_run_conf_mismatch() {
    let tmp = make_parts(&[], &[]);
    fs::write(tmp.path().join("run.conf.sha256"), format!("{}\n", "f".repeat(64))).unwrap();
    assert_refused(&tmp, "run.conf");
}

#[test]
fn merge_accepts_matching_run_conf_hash() {
    let tmp = make_parts(&[], &[]);
    fs::write(tmp.path().join("run.conf.sha256"), format!("{}\n", "0".repeat(64))).unwrap();
    merge_ok(&tmp);
}

#[test]
fn merge_refuses_sample_mismatch() {
    let tmp = make_parts(&[], &[]);
    let file = part_file_with_prefix(&tmp, "001", "summary.by-sample.");
    let text = fs::read_to_string(&file).unwrap();
    let mut lines: Vec<&str> = text.lines().collect();
    lines.remove(5);
    fs::write(&file, lines.join("\n") + "\n").unwrap();
    assert_refused(&tmp, "001");
}

#[test]
fn merge_refuses_sex_mismatch() {
    let tmp = make_parts(&[], &[]);
    let file = part_file_with_prefix(&tmp, "001", "summary.by-sample.");
    let text = fs::read_to_string(&file).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut cols: Vec<String> = lines[1].split('\t').map(str::to_owned).collect();
    cols[1] = if cols[1] == "0" { "1".into() } else { "0".into() };
    lines[1] = cols.join("\t");
    fs::write(&file, lines.join("\n") + "\n").unwrap();
    assert_refused(&tmp, "001");
    assert!(stderr(&merge_in(&tmp)).contains("Sex"), "the refusal names the Sex mismatch");
}

#[test]
fn merge_concatenates_unexplained_rows_in_job_order() {
    let tmp = make_parts(&[], &[]);
    let header = "CHROM\tPOS\tREF\tALT\tSAMPLE\n";
    let mut expected = header.to_string();
    for job in ["000", "001", "002"] {
        let file = part_file_with_prefix(&tmp, job, "qc_parquet_unexplained.");
        assert_eq!(fs::read_to_string(&file).unwrap(), header, "fixture parts are header-only");
        let rows = format!("chr19\t1{job}\tA\tC\tS{job}a\nchr19\t2{job}\tG\tT\tS{job}b\n");
        fs::write(&file, format!("{header}{rows}")).unwrap();
        expected.push_str(&rows);
    }
    let merged = merge_ok(&tmp);
    assert_eq!(read(&merged, "qc_parquet_unexplained.tsv"), expected);
    assert_eq!(expected.matches("CHROM").count(), 1);
}

#[test]
fn merge_refuses_row_outside_region() {
    let tmp = make_parts(&[], &[]);
    let file = part_file_with_prefix(&tmp, "000", "summary.snv.");
    let text = fs::read_to_string(&file).unwrap();
    let last: Vec<&str> = text.lines().last().unwrap().split('\t').collect();
    let mut row: Vec<String> = last.iter().map(|s| s.to_string()).collect();
    row[1] = "257999999".to_string(); // inside job 002's region, not job 000's
    fs::write(&file, format!("{text}{}\n", row.join("\t"))).unwrap();
    assert_refused(&tmp, "000");
}

#[test]
fn merge_refuses_mendelian_in_some_parts() {
    let fam = fam();
    let tmp = make_parts(&[], &["--fam-file", path_str(&fam)]);
    fs::remove_file(part_file_with_prefix(&tmp, "001", "mendelian_errors.")).unwrap();
    assert_refused(&tmp, "001");
}

#[test]
fn merge_refuses_a_plan_whose_regions_do_not_tile_the_span() {
    let tmp = make_parts(&[], &[]);
    let plan_path = tmp.path().join("plan.tsv");
    let plan = fs::read_to_string(&plan_path).unwrap();
    // Open a one-position gap before job 001 by moving its start up.
    let r = rows(&plan);
    let old = format!("{}:{}-{}", "chr19", r[1].start, r[1].end);
    let new = format!("{}:{}-{}", "chr19", r[1].start + 1, r[1].end);
    assert!(plan.contains(&old));
    fs::write(&plan_path, plan.replace(&old, &new)).unwrap();
    assert_refused(&tmp, "001");
}

#[test]
fn plain_invocation_still_parses() {
    let help = bin(&["--help"]);
    assert!(help.status.success());
    let text = stdout(&help);
    assert!(text.contains("split-plan") && text.contains("merge"), "{text}");

    let vcf = fixture("masked.vcf.gz");
    let dir = tempdir().unwrap();
    let output = bin(&[
        "--vcf",
        vcf.to_str().unwrap(),
        "--flash",
        "--no-output-vcf",
        "-o",
        dir.path().to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(dir.path().join("summary.snv.tsv").exists());
}

#[test]
fn plain_invocation_without_input_still_errors() {
    let output = bin(&["--flash"]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("--vcf"), "{}", stderr(&output));
}

// ---------------------------------------------------------------------------------------------
// scripts/run_split.sh
// ---------------------------------------------------------------------------------------------

fn script() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("scripts/run_split.sh")
}

/// Runs `run_split.sh` (optionally from `cwd`) with `--bin` set to the test binary; `args` are
/// everything else, including `--vcf`, `--sample-map`, `-o` and any `-- extra` tail.
fn run_script_in(cwd: Option<&Path>, args: &[&str]) -> Output {
    run_script_with_bin(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"), cwd, args)
}

fn run_script_with_bin(bin: &str, cwd: Option<&Path>, args: &[&str]) -> Output {
    let mut cmd = Command::new("bash");
    cmd.arg(script()).args(["--bin", bin]).args(args);
    if let Some(cwd) = cwd {
        cmd.current_dir(cwd);
    }
    cmd.output().expect("failed to run run_split.sh")
}

/// The fixture VCF + sample map into `out`; `opts` are runner options, `extra` the `-- ` tail.
fn runner(vcf: &Path, out: &Path, opts: &[&str], extra: &[&str]) -> Output {
    let sample_map = fixture("sample_map.parquet");
    let mut args = vec![
        "--vcf",
        path_str(vcf),
        "--sample-map",
        path_str(&sample_map),
        "-o",
        path_str(out),
    ];
    args.extend_from_slice(opts);
    if !extra.is_empty() {
        args.push("--");
        args.extend_from_slice(extra);
    }
    run_script_in(None, &args)
}

fn runner_ok(vcf: &Path, out: &Path, opts: &[&str], extra: &[&str]) -> Output {
    let output = runner(vcf, out, opts, extra);
    assert!(
        output.status.success(),
        "run_split.sh failed ({:?}):\n{}\n{}",
        output.status.code(),
        stdout(&output),
        stderr(&output)
    );
    output
}

fn copy_dir(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_dir(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), target).unwrap();
        }
    }
}

fn merged_files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".tsv") && !n.starts_with("plan"))
        .collect();
    names.sort();
    names
}

fn split_equals_single_run(reader: &str, single_reader_flags: &[&str]) {
    let fam = fam();
    let extra = ["--fam-file", path_str(&fam)];
    let out = tempdir().unwrap();
    runner_ok(&fixture("masked.vcf.gz"), out.path(), &["-j", "3", "--reader", reader], &extra);

    let mut single_extra = extra.to_vec();
    single_extra.extend_from_slice(single_reader_flags);
    let single = single_run(None, &single_extra);
    assert_same_outputs(out.path(), single.path(), "");
    assert!(read(out.path(), "summary.snv.tsv").lines().count() > 3);

    let summary = read(out.path(), "split_summary.txt");
    assert!(summary.contains("jobs: 3"), "{summary}");
    assert!(summary.contains(&format!("reader: {reader}")), "{summary}");
    assert!(summary.contains("vcf_bytes_per_second: "), "{summary}");
    assert!(!summary.contains("effective_read_rate"), "{summary}");
    assert!(out.path().join("host_stats.log").exists());
}

/// `--reader pio` is still accepted; from v0.5.0 it runs the same `--flash` as `--reader flash`.
#[test]
fn split_equals_single_run_pio() {
    split_equals_single_run("pio", &[]);
}

#[test]
fn split_equals_single_run_flash() {
    split_equals_single_run("flash", &[]);
}

#[test]
fn split_with_region() {
    let fam = fam();
    let extra = ["--fam-file", path_str(&fam)];
    let region = fs::read_to_string(fixture("boundary_region")).unwrap();
    let region = region.trim();
    let out = tempdir().unwrap();
    runner_ok(&fixture("masked.vcf.gz"), out.path(), &["-j", "2", "--region", region], &extra);
    let single = single_run(Some(region), &extra);
    let sfx = format!(".{}", region.replace([':', '-'], "_"));
    assert_same_outputs(out.path(), single.path(), &sfx);
    assert!(
        read(out.path(), "split_summary.txt").contains("n/a"),
        "bytes covered is n/a for a region run"
    );
}

#[test]
fn run_conf_fingerprint_is_live_in_merge() {
    let out = tempdir().unwrap();
    runner_ok(&fixture("masked.vcf.gz"), out.path(), &["-j", "3"], &[]);

    let hash = read(out.path(), "run.conf.sha256");
    assert_eq!(hash.len(), 65, "{hash:?}");
    assert!(hash.ends_with('\n') && hash[..64].chars().all(|c| c.is_ascii_hexdigit()), "{hash:?}");
    let sha = Command::new("sha256sum").arg(out.path().join("run.conf")).output().unwrap();
    assert_eq!(&stdout(&sha)[..64], &hash[..64], "run.conf.sha256 is not sha256 of run.conf");

    let conf = read(out.path(), "run.conf");
    assert!(conf.contains(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust")), "{conf}");

    for job in ["000", "001", "002"] {
        let ok = read(&out.path().join("parts").join(job), "job.ok");
        let lines: Vec<&str> = ok.lines().collect();
        assert_eq!(lines.len(), 2, "{ok:?}");
        assert!(
            lines[0].strip_prefix("wall_seconds=").unwrap().parse::<u64>().is_ok(),
            "{ok:?}"
        );
        assert_eq!(lines[1], format!("run_conf_sha256={}", &hash[..64]));
    }

    // Merging by hand uses the default lookup of run.conf.sha256 next to plan.tsv.
    let merge = |dest: &Path| {
        bin(&[
            "merge",
            "--plan",
            path_str(&out.path().join("plan.tsv")),
            "--parts",
            path_str(&out.path().join("parts")),
            "-o",
            path_str(dest),
        ])
    };
    let again = tempdir().unwrap();
    let ok = merge(again.path());
    assert!(ok.status.success(), "{}", stderr(&ok));
    assert_eq!(read(out.path(), "summary.snv.tsv"), read(again.path(), "summary.snv.tsv"));

    fs::write(out.path().join("run.conf.sha256"), format!("{}\n", "a".repeat(64))).unwrap();
    let refused = tempdir().unwrap();
    let bad = merge(refused.path());
    assert!(!bad.status.success());
    assert!(stderr(&bad).contains("run.conf"), "{}", stderr(&bad));
}

fn mtimes(out: &Path) -> Vec<std::time::SystemTime> {
    ["000", "001", "002"]
        .iter()
        .map(|j| fs::metadata(out.join("parts").join(j).join("job.ok")).unwrap().modified().unwrap())
        .collect()
}

#[test]
fn resume_skips_finished_jobs() {
    let out = tempdir().unwrap();
    let vcf = fixture("masked.vcf.gz");
    runner_ok(&vcf, out.path(), &["-j", "3"], &[]);
    let before = mtimes(out.path());
    let snv = read(out.path(), "summary.snv.tsv");
    let by_sample = read(out.path(), "summary.by-sample.tsv");

    let second = runner_ok(&vcf, out.path(), &["-j", "3"], &[]);
    assert!(stdout(&second).contains("3 jobs skipped"), "{}", stdout(&second));
    assert_eq!(mtimes(out.path()), before, "a finished job was re-run");
    assert_eq!(read(out.path(), "summary.snv.tsv"), snv);
    assert_eq!(read(out.path(), "summary.by-sample.tsv"), by_sample);
}

#[test]
fn resume_with_other_settings_errors() {
    let out = tempdir().unwrap();
    let vcf = fixture("masked.vcf.gz");
    runner_ok(&vcf, out.path(), &["-j", "3"], &[]);
    let before = mtimes(out.path());
    let merged_before = merged_files(out.path());
    let snv_mtime = fs::metadata(out.path().join("summary.snv.tsv")).unwrap().modified().unwrap();

    let second = runner(&vcf, out.path(), &["-j", "3"], &["--min-dp", "15"]);
    assert!(!second.status.success());
    assert!(stderr(&second).contains("run.conf"), "{}", stderr(&second));
    assert_eq!(mtimes(out.path()), before, "a job.ok changed");
    assert_eq!(merged_files(out.path()), merged_before);
    assert_eq!(
        fs::metadata(out.path().join("summary.snv.tsv")).unwrap().modified().unwrap(),
        snv_mtime,
        "outputs were re-merged"
    );
    // The fingerprint file itself is untouched.
    assert!(!read(out.path(), "run.conf").contains("min-dp"));
}

/// A stand-in for the binary that fails the job whose part dir is `<out>/parts/002` while the
/// marker file exists, and otherwise runs the real binary.
fn failing_wrapper(dir: &Path, marker: &Path) -> PathBuf {
    use std::os::unix::fs::PermissionsExt;
    let wrapper = dir.join("flaky_bin.sh");
    fs::write(
        &wrapper,
        format!(
            "#!/bin/sh\nif [ -e '{}' ]; then\n  case \"$*\" in\n    */parts/002*) echo 'injected failure' >&2; exit 7;;\n  esac\nfi\nexec '{}' \"$@\"\n",
            marker.display(),
            env!("CARGO_BIN_EXE_gcad_vcf_qc_rust")
        ),
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o755)).unwrap();
    wrapper
}

/// A stand-in for the binary that answers `--version` with `version`, writes the arguments of
/// every job (the calls with `--region`) to `<dir>/job_calls.txt`, and otherwise runs the real
/// binary.
fn versioned_wrapper(dir: &Path, version: &str) -> PathBuf {
    use std::os::unix::fs::PermissionsExt;
    let wrapper = dir.join("versioned_bin.sh");
    fs::write(
        &wrapper,
        format!(
            "#!/bin/sh\nif [ \"$1\" = --version ]; then echo '{version}'; exit 0; fi\ncase \"$*\" in\n  *--region*) echo \"$*\" >>'{calls}';;\nesac\nexec '{bin}' \"$@\"\n",
            calls = dir.join("job_calls.txt").display(),
            bin = env!("CARGO_BIN_EXE_gcad_vcf_qc_rust")
        ),
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o755)).unwrap();
    wrapper
}

/// Runs a 3-job split with a binary that reports `version` and returns each job's arguments.
fn job_calls(version: &str, reader: &str) -> Vec<String> {
    let work = tempdir().unwrap();
    let wrapper = versioned_wrapper(work.path(), version);
    let out = work.path().join("out");
    let vcf = fixture("masked.vcf.gz");
    let sample_map = fixture("sample_map.parquet");
    let args = [
        "--vcf",
        path_str(&vcf),
        "--sample-map",
        path_str(&sample_map),
        "-o",
        path_str(&out),
        "-j",
        "3",
        "--reader",
        reader,
    ];
    let output = run_script_with_bin(path_str(&wrapper), None, &args);
    assert!(output.status.success(), "{}\n{}", stdout(&output), stderr(&output));
    let calls: Vec<String> = read(work.path(), "job_calls.txt").lines().map(str::to_owned).collect();
    assert_eq!(calls.len(), 3, "{calls:?}");
    calls
}

/// From v0.5.0 `--flash` always reads in a background thread, so both readers run `--flash`;
/// only a binary before v0.5.0 needs `--parallel-io` for that.
#[test]
fn reader_flags_follow_the_binary_version() {
    for (version, reader, parallel_io) in [
        ("gcad_vcf_qc_rust 0.4.2-ca73e2d", "pio", true),
        ("gcad_vcf_qc_rust 0.4.2-ca73e2d", "flash", false),
        ("gcad_vcf_qc_rust 0.5.0-abcdef0", "pio", false),
        ("gcad_vcf_qc_rust 0.5.0-abcdef0", "flash", false),
        ("gcad_vcf_qc_rust 1.0.0", "pio", false),
    ] {
        for call in job_calls(version, reader) {
            let args: Vec<&str> = call.split(' ').collect();
            assert!(args.contains(&"--flash"), "{version} {reader}: {call}");
            assert_eq!(args.contains(&"--parallel-io"), parallel_io, "{version} {reader}: {call}");
        }
    }
}

#[test]
fn failed_job_blocks_merge_and_retry_succeeds() {
    let fam = fam();
    let extra = ["--fam-file", path_str(&fam)];
    let work = tempdir().unwrap();
    let marker = work.path().join("fail.marker");
    fs::write(&marker, "").unwrap();
    let wrapper = failing_wrapper(work.path(), &marker);
    let out = work.path().join("out");
    let vcf = fixture("masked.vcf.gz");
    let sample_map = fixture("sample_map.parquet");
    let args = [
        "--vcf",
        path_str(&vcf),
        "--sample-map",
        path_str(&sample_map),
        "-o",
        path_str(&out),
        "-j",
        "3",
        "--",
        "--fam-file",
        path_str(&fam),
    ];

    let failed = run_script_with_bin(path_str(&wrapper), None, &args);
    assert_eq!(failed.status.code(), Some(1), "{}", stderr(&failed));
    let err = stderr(&failed);
    assert!(err.contains("job 002 FAILED") && err.contains("exit code 7"), "{err}");
    assert!(err.contains("injected failure"), "last stdout lines are reported: {err}");
    assert!(!err.contains("job 000") && !err.contains("job 001"), "{err}");
    assert!(merged_files(&out).is_empty(), "merged outputs after a failed job: {:?}", merged_files(&out));
    let parts = out.join("parts");
    assert!(parts.join("000/job.ok").exists());
    assert!(parts.join("001/job.ok").exists());
    assert!(!parts.join("002/job.ok").exists());
    let ok0 = fs::metadata(parts.join("000/job.ok")).unwrap().modified().unwrap();

    fs::remove_file(&marker).unwrap();
    let retry = run_script_with_bin(path_str(&wrapper), None, &args);
    assert!(retry.status.success(), "{}\n{}", stdout(&retry), stderr(&retry));
    assert!(stdout(&retry).contains("2 jobs skipped"), "{}", stdout(&retry));
    assert_eq!(fs::metadata(parts.join("000/job.ok")).unwrap().modified().unwrap(), ok0);
    let single = single_run(None, &extra);
    assert_same_outputs(&out, single.path(), "");
}

#[test]
fn missing_companion_is_refused_before_any_job() {
    let work = tempdir().unwrap();
    let data = work.path().join("data");
    copy_dir(&fixture(""), &data);
    let vcf = data.join("masked.vcf.gz");
    let out = work.path().join("out");
    fs::create_dir_all(&out).unwrap();
    let plan = split_plan_for(&vcf, &out.join("plan.tsv"));
    assert!(plan.status.success(), "{}", stderr(&plan));
    fs::remove_file(data.join("masked.vcf.gz.shard_2.qc.parquet")).unwrap();

    let output = runner(&vcf, &out, &["-j", "3"], &[]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("shard_2"), "{}", stderr(&output));
    assert!(!out.join("parts").exists(), "a job ran");
}

fn split_plan_for(vcf: &Path, plan: &Path) -> Output {
    bin(&["split-plan", "--vcf", path_str(vcf), "-o", path_str(plan)])
}

#[test]
fn relative_paths_from_other_cwd() {
    let cwd = tempdir().unwrap();
    copy_dir(&fixture(""), &cwd.path().join("data"));
    let output = run_script_in(
        Some(cwd.path()),
        &[
            "--vcf",
            "data/masked.vcf.gz",
            "--sample-map",
            "data/sample_map.parquet",
            "-o",
            "out",
            "-j",
            "3",
        ],
    );
    assert!(output.status.success(), "{}\n{}", stdout(&output), stderr(&output));
    let out = cwd.path().join("out");
    let plan = read(&out, "plan.tsv");
    assert!(Path::new(meta(&plan, "vcf")).is_absolute(), "{plan}");
    for row in rows(&plan) {
        assert!(row.companions.iter().all(|c| Path::new(c).is_absolute()), "{plan}");
    }
    assert!(read(&out, "run.conf").lines().all(|l| !l.contains("data/") || l.contains(cwd.path().to_str().unwrap())));
    assert!(out.join("summary.snv.tsv").exists());
}

#[test]
fn extra_args_with_spaces() {
    let dir = tempdir().unwrap();
    let spaced = dir.path().join("a dir with spaces");
    fs::create_dir_all(&spaced).unwrap();
    let fam_copy = spaced.join("pedigree copy.fam");
    fs::copy(fam(), &fam_copy).unwrap();

    let out = dir.path().join("out");
    runner_ok(
        &fixture("masked.vcf.gz"),
        &out,
        &["-j", "3"],
        &["--fam-file", path_str(&fam_copy)],
    );
    let fam = fam();
    let single = single_run(None, &["--fam-file", path_str(&fam)]);
    assert_same_outputs(&out, single.path(), "");
    assert!(read(&out, "mendelian_errors.tsv").lines().count() > 1);
}

#[test]
fn rejects_forbidden_extra_args() {
    let region = ["--region", "chr19:1-10"];
    let cases: [[&str; 2]; 7] = [
        region,
        ["--qc-parquet", "x.parquet"],
        ["-o", "elsewhere"],
        ["--output-dir", "elsewhere"],
        ["--vcf", "other.vcf.gz"],
        ["--sav", "other.sav"],
        ["--sample-map", "other.parquet"],
    ];
    for case in cases {
        let out = tempdir().unwrap();
        let output = runner(&fixture("masked.vcf.gz"), out.path(), &[], &case);
        assert!(!output.status.success(), "{case:?} was accepted");
        assert!(stderr(&output).contains(case[0]), "{case:?}: {}", stderr(&output));
        assert!(!out.path().join("parts").exists(), "{case:?}: a job ran");
    }
}

#[test]
fn preflight_requires_an_index_next_to_the_vcf() {
    let dir = tempdir().unwrap();
    let vcf = dir.path().join("masked.vcf.gz");
    fs::copy(fixture("masked.vcf.gz"), &vcf).unwrap();
    let out = dir.path().join("out");
    let output = runner(&vcf, &out, &[], &[]);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("index"), "{}", stderr(&output));
    assert!(!out.join("plan.tsv").exists());
}

/// Runs the fixture split once with `fam` and `map` (inputs the test may edit afterwards).
fn first_run_with_inputs(out: &Path, fam: &Path, map: &Path) {
    let vcf = fixture("masked.vcf.gz");
    let output = run_script_in(None, &script_args(&vcf, map, out, fam));
    assert!(output.status.success(), "{}\n{}", stdout(&output), stderr(&output));
}

fn script_args<'a>(vcf: &'a Path, map: &'a Path, out: &'a Path, fam: &'a Path) -> Vec<&'a str> {
    vec![
        "--vcf",
        path_str(vcf),
        "--sample-map",
        path_str(map),
        "-o",
        path_str(out),
        "-j",
        "3",
        "--",
        "--fam-file",
        path_str(fam),
    ]
}

/// A second invocation with edited inputs must be refused: no job.ok touched, nothing re-merged.
fn assert_resume_refused(second: &Output) {
    assert!(!second.status.success(), "{}", stdout(second));
    assert!(stderr(second).contains("run.conf"), "{}", stderr(second));
}

#[test]
fn resume_after_fam_edit_errors() {
    let dir = tempdir().unwrap();
    let fam_copy = dir.path().join("pedigree.fam");
    fs::copy(fam(), &fam_copy).unwrap();
    let out = dir.path().join("out");
    let map = fixture("sample_map.parquet");
    first_run_with_inputs(&out, &fam_copy, &map);
    let before = mtimes(&out);
    let snv_mtime = fs::metadata(out.join("summary.snv.tsv")).unwrap().modified().unwrap();

    // Flip the Sex column (column 6) of the first sample in place; same size, so only the
    // content differs.
    let text = fs::read_to_string(&fam_copy).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut cols: Vec<String> = lines[0].split('\t').map(str::to_owned).collect();
    cols[5] = if cols[5] == "0" { "1".into() } else { "0".into() };
    lines[0] = cols.join("\t");
    fs::write(&fam_copy, lines.join("\n") + "\n").unwrap();

    let vcf = fixture("masked.vcf.gz");
    let second = run_script_in(None, &script_args(&vcf, &map, &out, &fam_copy));
    assert_resume_refused(&second);
    assert!(stderr(&second).contains("pedigree.fam"), "{}", stderr(&second));
    assert_eq!(mtimes(&out), before, "a job.ok changed");
    assert_eq!(
        fs::metadata(out.join("summary.snv.tsv")).unwrap().modified().unwrap(),
        snv_mtime,
        "outputs were re-merged"
    );
}

/// Flips the Sex column (column 6) of the first sample in place (same size, only content differs).
fn flip_first_sex(fam_copy: &Path) {
    let text = fs::read_to_string(fam_copy).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut cols: Vec<String> = lines[0].split('\t').map(str::to_owned).collect();
    cols[5] = if cols[5] == "0" { "1".into() } else { "0".into() };
    lines[0] = cols.join("\t");
    fs::write(fam_copy, lines.join("\n") + "\n").unwrap();
}

#[test]
fn resume_after_fam_edit_with_equals_form_errors() {
    // `--fam-file=<path>` is fingerprinted like `--fam-file <path>`.
    let dir = tempdir().unwrap();
    let fam_copy = dir.path().join("pedigree.fam");
    fs::copy(fam(), &fam_copy).unwrap();
    let out = dir.path().join("out");
    let vcf = fixture("masked.vcf.gz");
    let map = fixture("sample_map.parquet");
    let fam_arg = format!("--fam-file={}", path_str(&fam_copy));
    let args = [
        "--vcf",
        path_str(&vcf),
        "--sample-map",
        path_str(&map),
        "-o",
        path_str(&out),
        "-j",
        "3",
        "--",
        fam_arg.as_str(),
    ];
    let first = run_script_in(None, &args);
    assert!(first.status.success(), "{}\n{}", stdout(&first), stderr(&first));
    let conf = read(&out, "run.conf");
    assert!(
        conf.lines().any(|l| l.starts_with("file_sha256=") && l.contains("pedigree.fam:")),
        "no file_sha256 line for the --opt=value file:\n{conf}"
    );
    let before = mtimes(&out);

    flip_first_sex(&fam_copy);
    let second = run_script_in(None, &args);
    assert_resume_refused(&second);
    assert!(stderr(&second).contains("pedigree.fam"), "{}", stderr(&second));
    assert_eq!(mtimes(&out), before, "a job.ok changed");
}

#[test]
fn attached_short_option_file_is_fingerprinted() {
    // `-cFILE` (clap's attached short form) gets a file_sha256 line too. The jobs themselves may
    // reject the value; only run.conf is under test.
    let dir = tempdir().unwrap();
    let cfg = dir.path().join("settings.toml");
    fs::write(&cfg, "min_dp = 10\n").unwrap();
    let out = dir.path().join("out");
    let attached = format!("-c{}", path_str(&cfg));
    let _ = runner(&fixture("masked.vcf.gz"), &out, &["-j", "3"], &[attached.as_str()]);
    let conf = read(&out, "run.conf");
    assert!(
        conf.lines().any(|l| l.starts_with("file_sha256=") && l.contains("settings.toml:")),
        "{conf}"
    );
}

#[test]
fn resume_after_sample_map_change_errors() {
    let dir = tempdir().unwrap();
    let map_copy = dir.path().join("sample_map.parquet");
    fs::copy(fixture("sample_map.parquet"), &map_copy).unwrap();
    let out = dir.path().join("out");
    let fam = fam();
    first_run_with_inputs(&out, &fam, &map_copy);
    let before = mtimes(&out);

    fs::copy(fixture("sample_map_shuffled.parquet"), &map_copy).unwrap();
    let vcf = fixture("masked.vcf.gz");
    let second = run_script_in(None, &script_args(&vcf, &map_copy, &out, &fam));
    assert_resume_refused(&second);
    assert!(stderr(&second).contains("sample_map"), "{}", stderr(&second));
    assert_eq!(mtimes(&out), before, "a job.ok changed");
}

#[test]
fn resume_after_input_replaced_errors() {
    // The VCF and companions are fingerprinted by size+mtime: touching a companion invalidates it.
    let dir = tempdir().unwrap();
    let data = dir.path().join("data");
    copy_dir(&fixture(""), &data);
    let vcf = data.join("masked.vcf.gz");
    let out = dir.path().join("out");
    runner_ok(&vcf, &out, &["-j", "3"], &[]);
    let before = mtimes(&out);

    let shard = fs::OpenOptions::new()
        .write(true)
        .open(data.join("masked.vcf.gz.shard_1.qc.parquet"))
        .unwrap();
    shard.set_modified(std::time::SystemTime::now() + std::time::Duration::from_secs(5)).unwrap();
    drop(shard);

    let second = runner(&vcf, &out, &["-j", "3"], &[]);
    assert_resume_refused(&second);
    assert!(stderr(&second).contains("shard_1"), "{}", stderr(&second));
    assert_eq!(mtimes(&out), before, "a job.ok changed");
}

/// A stand-in binary that, when a job for `<out>/parts/001` starts, atomically replaces
/// `target` with `replacement` (once), then runs the real binary.
fn editing_wrapper(dir: &Path, target: &Path, replacement: &Path) -> PathBuf {
    use std::os::unix::fs::PermissionsExt;
    let wrapper = dir.join("editing_bin.sh");
    fs::write(
        &wrapper,
        format!(
            "#!/bin/sh\ncase \"$*\" in\n  */parts/001*) cp '{r}' '{t}.swap' && mv '{t}.swap' '{t}';;\nesac\nexec '{b}' \"$@\"\n",
            r = replacement.display(),
            t = target.display(),
            b = env!("CARGO_BIN_EXE_gcad_vcf_qc_rust")
        ),
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o755)).unwrap();
    wrapper
}

#[test]
fn input_changed_while_jobs_ran_blocks_the_merge() {
    let work = tempdir().unwrap();
    let fam_copy = work.path().join("pedigree.fam");
    fs::copy(fam(), &fam_copy).unwrap();
    let edited = work.path().join("edited.fam");
    fs::copy(fam(), &edited).unwrap();
    flip_first_sex(&edited);
    let wrapper = editing_wrapper(work.path(), &fam_copy, &edited);
    let out = work.path().join("out");
    let vcf = fixture("masked.vcf.gz");
    let map = fixture("sample_map.parquet");
    let output = run_script_with_bin(
        path_str(&wrapper),
        None,
        &script_args(&vcf, &map, &out, &fam_copy),
    );
    assert_eq!(output.status.code(), Some(1), "{}\n{}", stdout(&output), stderr(&output));
    let err = stderr(&output);
    assert!(err.contains("inputs changed while the jobs ran; nothing merged"), "{err}");
    assert!(err.contains("file_sha256"), "the differing lines are printed: {err}");
    assert!(merged_files(&out).is_empty(), "merged outputs: {:?}", merged_files(&out));
    assert!(!out.join("split_summary.txt").exists());
    assert!(out.join("parts/000/job.ok").exists(), "the jobs themselves finished");
}

#[test]
fn leftover_merge_tmp_files_are_swept() {
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir_all(out.join(".merge-tmp.99999.dir")).unwrap();
    fs::write(out.join(".merge-tmp.99999.summary.snv.tsv"), "x").unwrap();
    runner_ok(&fixture("masked.vcf.gz"), &out, &["-j", "3"], &[]);
    let left: Vec<_> = fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with(".merge-tmp."))
        .collect();
    assert!(left.is_empty(), "{left:?}");
}

#[test]
fn output_directory_with_equals_sign_works_and_logs_into_the_part() {
    let dir = tempdir().unwrap();
    let out = dir.path().join("chrom=chr19").join("out");
    fs::create_dir_all(&out).unwrap();
    runner_ok(&fixture("masked.vcf.gz"), &out, &["-j", "3"], &[]);
    let log = out.join("parts/000/run.log");
    assert!(log.exists(), "{} is missing", log.display());
    assert!(!fs::read_to_string(&log).unwrap().is_empty(), "run.log is empty");
}

#[test]
fn non_canonical_region_is_rejected_before_planning() {
    for region in ["chr19:0100-2000", "chr19:+100-2000", "chr19:100-02000", "chr19:100", "chr19:1-2-3", "chr19:100-"] {
        let out = tempdir().unwrap();
        let output = runner(&fixture("masked.vcf.gz"), out.path(), &["--region", region], &[]);
        assert!(!output.status.success(), "{region} was accepted");
        let err = stderr(&output);
        assert!(err.contains("--region") && err.contains("chr:start-end"), "{region}: {err}");
        assert!(!out.path().join("plan.tsv").exists(), "{region}: a plan was made");
    }
}

#[test]
fn second_runner_on_same_out_is_refused() {
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir_all(&out).unwrap();
    let lock = out.join(".lock");
    // Hold the lock from another process until the test ends.
    let mut holder = Command::new("bash")
        .args(["-c", "exec 9>\"$1\"; flock -n 9 || exit 3; echo held; exec sleep 60", "_"])
        .arg(&lock)
        .stdout(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    {
        use std::io::BufRead;
        let mut line = String::new();
        std::io::BufReader::new(holder.stdout.as_mut().unwrap()).read_line(&mut line).unwrap();
        assert_eq!(line.trim(), "held");
    }

    let output = runner(&fixture("masked.vcf.gz"), &out, &["-j", "3"], &[]);
    holder.kill().unwrap();
    holder.wait().unwrap();
    assert!(!output.status.success());
    assert!(stderr(&output).contains(".lock"), "{}", stderr(&output));
    assert!(!out.join("parts").exists() && !out.join("plan.tsv").exists(), "work started");

    // Once the holder is gone the same command runs.
    runner_ok(&fixture("masked.vcf.gz"), &out, &["-j", "3"], &[]);
}

/// The jobs' logs go to files, so the runner itself says that `--chrx` miscounts males in the PARs.
#[test]
fn runner_warns_about_chrx() {
    let fam = fam();
    let run = |flags: &[&str]| {
        let tmp = tempdir().unwrap();
        let extra: Vec<&str> = ["--fam-file", path_str(&fam)].iter().chain(flags).copied().collect();
        stderr(&runner_ok(&fixture("masked.vcf.gz"), &tmp.path().join("out"), &[], &extra))
    };
    const WARNING: &str = "use --par-aware instead of --chrx";
    assert!(run(&["--chrx"]).contains(WARNING));
    assert!(!run(&["--par-aware"]).contains(WARNING));
    assert!(!run(&["--chrx", "--par-aware"]).contains(WARNING));
}
