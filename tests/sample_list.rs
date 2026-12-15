//! `--sample-list` with a pedigree: the outputs are those of a VCF that holds only the listed
//! samples. A listed child's parent that is not on the list does not count as a parent, and the
//! pedigree follows the samples that are read, not their positions in the file.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use tempfile::{tempdir, TempDir};

const META: &str = "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
##contig=<ID=chr1,length=248956422>
";

const SAMPLES: [&str; 8] = ["DAD1", "MOM1", "KID1", "SOLO", "DAD2", "MOM2", "KID2", "KID3"];

/// KID1 and KID2 have both parents in the VCF, KID3 only a father. Sex 0 is male.
const FAM: &str = "\
DAD1\tF1\tDAD1\t0\t0\t0\t-9
MOM1\tF1\tMOM1\t0\t0\t1\t-9
KID1\tF1\tKID1\tDAD1\tMOM1\t0\t-9
SOLO\tF3\tSOLO\t0\t0\t1\t-9
DAD2\tF2\tDAD2\t0\t0\t0\t-9
MOM2\tF2\tMOM2\t0\t0\t1\t-9
KID2\tF2\tKID2\tDAD2\tMOM2\t1\t-9
KID3\tF2\tKID3\tDAD2\t0\t0\t-9
";

/// 60 records, every fourth with two alts, holding the columns of `samples`. The genotypes follow a
/// fixed pattern with no regard to the families, so there are plenty of Mendelian errors.
fn vcf_text(samples: &[&str]) -> String {
    let mut text = format!("{META}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n", samples.join("\t"));
    for i in 0..60 {
        let two_alts = i % 4 == 3;
        let alt = if two_alts { "G,T" } else { "G" };
        text += &format!("chr1\t{}\t.\tA\t{alt}\t200\tPASS\t.\tGT:DP:GQ", 1000 + 10 * i);
        for sample in samples {
            let j = SAMPLES.iter().position(|s| s == sample).unwrap();
            let pattern = (i * 7 + j * j * 3 + i * j + i / 5) % 5;
            let gt = if two_alts {
                ["0/0", "0/1", "1/2", "2/2", "0/2"][pattern]
            } else {
                ["0/0", "0/1", "1/1", "0/0", "0/1"][pattern]
            };
            let dp = if (i + 2 * j) % 11 == 0 { 5 } else { 30 };
            text += &format!("\t{gt}:{dp}:50");
        }
        text.push('\n');
    }
    text
}

fn write_vcf(path: &Path, samples: &[&str]) {
    let mut writer = noodles_bgzf::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_all(vcf_text(samples).as_bytes()).unwrap();
    writer.finish().unwrap();
}

fn run(input: &[&str], list: Option<&[&str]>) -> TempDir {
    let dir = tempdir().unwrap();
    let fam = dir.path().join("in.fam");
    fs::write(&fam, FAM).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"));
    command.args(input).arg("--fam-file").arg(&fam);
    if let Some(list) = list {
        let path = dir.path().join("samples.txt");
        fs::write(&path, list.join("\n")).unwrap();
        command.arg("--sample-list").arg(path);
    }
    let output = command
        .args(["--min-dp", "10", "--min-gq", "20", "--no-output-vcf", "-o"])
        .arg(dir.path().join("out"))
        .output()
        .unwrap();
    assert!(output.status.success(), "{input:?} {list:?}:\n{}", String::from_utf8_lossy(&output.stderr));
    dir
}

/// Data rows of the output file whose name starts with `prefix`.
fn rows(dir: &TempDir, prefix: &str) -> Vec<String> {
    let found: Vec<PathBuf> = fs::read_dir(dir.path().join("out"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.file_name().unwrap().to_str().unwrap().starts_with(prefix))
        .collect();
    assert_eq!(found.len(), 1, "{prefix}: {found:?}");
    fs::read_to_string(&found[0]).unwrap().lines().skip(1).map(str::to_string).collect()
}

/// Rows of summary.by-sample for the `samples` (reading without --flash also lists the others).
fn sample_rows(dir: &TempDir, samples: &[&str]) -> Vec<String> {
    let mut rows = rows(dir, "summary.by-sample");
    rows.retain(|row| samples.contains(&row.split('\t').next().unwrap()));
    assert_eq!(rows.len(), samples.len());
    rows
}

/// What each list leaves out: an unrelated sample in the middle, a parent, a child, a whole family,
/// and (listed in another order than the VCF's) the first sample.
const LISTS: [(&str, &[&str]); 5] = [
    ("no SOLO", &["DAD1", "MOM1", "KID1", "DAD2", "MOM2", "KID2", "KID3"]),
    ("no MOM1", &["DAD1", "KID1", "SOLO", "DAD2", "MOM2", "KID2", "KID3"]),
    ("no KID1", &["DAD1", "MOM1", "SOLO", "DAD2", "MOM2", "KID2", "KID3"]),
    ("no family 1", &["SOLO", "DAD2", "MOM2", "KID2", "KID3"]),
    ("no DAD1, reordered", &["KID3", "KID2", "MOM2", "DAD2", "KID1", "SOLO", "MOM1"]),
];

/// `input` holds all samples; its runs with each list equal runs of `flags` on a VCF that holds
/// only the listed samples.
fn check_lists(input: &[&str], flags: &[&str]) {
    for (what, list) in LISTS {
        let in_file_order: Vec<&str> = SAMPLES.into_iter().filter(|s| list.contains(s)).collect();
        let dir = tempdir().unwrap();
        let subset = dir.path().join("subset.vcf.gz");
        write_vcf(&subset, &in_file_order);
        let want = run(&[&["--vcf", subset.to_str().unwrap()], flags].concat(), None);
        let got = run(input, Some(list));
        assert!(!rows(&want, "mendelian_errors").is_empty(), "{what}");
        assert_eq!(rows(&got, "mendelian_errors"), rows(&want, "mendelian_errors"), "{what}, {input:?}");
        assert_eq!(rows(&got, "summary.snv"), rows(&want, "summary.snv"), "{what}, {input:?}");
        assert_eq!(sample_rows(&got, list), sample_rows(&want, list), "{what}, {input:?}");
    }
}

#[test]
fn sample_list_equals_subset_vcf_flash() {
    let dir = tempdir().unwrap();
    let all = dir.path().join("all.vcf.gz");
    write_vcf(&all, &SAMPLES);
    check_lists(&["--vcf", all.to_str().unwrap(), "--flash"], &["--flash"]);
}

#[test]
fn sample_list_equals_subset_vcf_htslib() {
    let dir = tempdir().unwrap();
    let all = dir.path().join("all.vcf.gz");
    write_vcf(&all, &SAMPLES);
    check_lists(&["--vcf", all.to_str().unwrap()], &[]);
}

/// tests/data/sample_list.sav is `vcf_text(&SAMPLES)`, written with `sav import --phasing none`.
#[test]
fn sample_list_equals_subset_vcf_sav() {
    let sav = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sample_list.sav");
    check_lists(&["--sav", sav.to_str().unwrap()], &["--flash"]);
}

/// The Mendelian rows of a site follow the order of the children in the file, in every run.
#[test]
fn mendelian_rows_are_in_file_order() {
    let dir = tempdir().unwrap();
    let all = dir.path().join("all.vcf.gz");
    write_vcf(&all, &SAMPLES);
    for flags in [&["--flash"][..], &[]] {
        for _ in 0..8 {
            let out = run(&[&["--vcf", all.to_str().unwrap()], flags].concat(), None);
            let path = fs::read_dir(out.path().join("out"))
                .unwrap()
                .map(|entry| entry.unwrap().path())
                .find(|path| path.file_name().unwrap().to_str().unwrap().starts_with("mendelian_errors"))
                .unwrap();
            let text = fs::read_to_string(path).unwrap();
            let order: Vec<(u32, usize)> = text
                .lines()
                .skip(1)
                .map(|row| {
                    let fields: Vec<&str> = row.split('\t').collect();
                    let child = SAMPLES.iter().position(|s| *s == fields[2]).unwrap();
                    (fields[4].parse().unwrap(), child)
                })
                .collect();
            assert!(order.windows(2).any(|w| w[0].0 == w[1].0), "no site with two rows");
            assert!(order.is_sorted(), "{flags:?}: {order:?}");
        }
    }
}
