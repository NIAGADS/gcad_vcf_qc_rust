//! End-to-end run of `--chrx` mode on a small hand-written VCF.
//!
//! On chrX, males (fam sex 0) are hemizygous: their genotype counts are reported separately
//! from females' as `male;female`, a male het call is a failure counted in MaleHet and FailRA,
//! and a passing male call contributes one allele to AltAF instead of two. Records on other
//! chromosomes are counted as usual. Every expected value below is worked out by hand from
//! the genotypes.

use std::collections::HashMap;
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use tempfile::tempdir;

/// M1 and M2 are male, F1 and F2 female. A call passes with DP >= 10 and GQ >= 20.
const VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1>
##contig=<ID=chrX>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tM1\tM2\tF1\tF2
chr1\t500\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\t0/0:30:50\t0/1:30:50\t0/0:30:50
chrX\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:50\t1/1:30:50\t0/1:30:50\t0/0:5:50
chrX\t2000\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\t0/0:30:50\t1/1:30:50\t./.:0:0
chrX\t3000\t.\tA\tC,G\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:50\t0/0:30:50\t1/2:30:50\t0/2:30:50
";

/// Legacy layout: sample, family, sample, father, mother, sex (0 male, 1 female), phenotype.
const FAM: &str = "\
M1\tF_M1\tM1\t0\t0\t0\t-9
M2\tF_M2\tM2\t0\t0\t0\t-9
F1\tF_F1\tF1\t0\t0\t1\t-9
F2\tF_F2\tF2\t0\t0\t1\t-9
";

/// summary.snv rows keyed by POS, each a map from column name to value.
fn run_chrx(dir: &Path) -> HashMap<String, HashMap<String, String>> {
    let vcf = dir.join("chrx.vcf.gz");
    let mut writer = noodles_bgzf::io::Writer::new(fs::File::create(&vcf).unwrap());
    writer.write_all(VCF.as_bytes()).unwrap();
    writer.finish().unwrap();
    let fam = dir.join("chrx.fam");
    fs::write(&fam, FAM).unwrap();
    let out = dir.join("out");

    let output = Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
        .arg("--vcf")
        .arg(&vcf)
        .arg("--flash")
        .arg("--chrx")
        .arg("--fam-file")
        .arg(&fam)
        .args(["--min-dp", "10", "--min-gq", "20", "--no-output-vcf", "-o"])
        .arg(&out)
        .output()
        .expect("failed to run gcad_vcf_qc_rust");
    assert!(
        output.status.success(),
        "run failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let text = fs::read_to_string(out.join("summary.snv.tsv")).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            let row: HashMap<String, String> = header
                .iter()
                .zip(line.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect();
            (row["POS"].clone(), row)
        })
        .collect()
}

fn assert_columns(rows: &HashMap<String, HashMap<String, String>>, pos: &str, expected: &[(&str, &str)]) {
    let row = rows.get(pos).unwrap_or_else(|| panic!("no summary.snv row for POS {pos}"));
    for (column, value) in expected {
        assert_eq!(row[*column], *value, "POS {pos} column {column}");
    }
}

#[test]
fn chrx_mode_counts_males_and_females_separately() {
    let dir = tempdir().unwrap();
    let rows = run_chrx(dir.path());
    assert_eq!(rows.len(), 4, "one row per record");

    // chr1 is not chrX: plain counts, and M1's het is an ordinary passing het.
    // AltAF = 2 alt alleles / 8.
    assert_columns(&rows, "500", &[
        ("CHR", "chr1"),
        ("PassRR", "2"),
        ("PassRA", "2"),
        ("PassAA", "0"),
        ("FailRR", "0"),
        ("FailRA", "0"),
        ("FailAA", "0"),
        ("Missing", "0"),
        ("GT_Failed", "0"),
        ("MaleHet", "0"),
        ("AltAF", "0.25"),
    ]);

    // M1 0/0 and M2 1/1 pass as males; F1 0/1 passes; F2 0/0 fails on DP.
    // AltAF = (M2 1 + F1 1) / (M1 1 + M2 1 + F1 2) = 2/4.
    assert_columns(&rows, "1000", &[
        ("CHR", "chrX"),
        ("PassRR", "1;0"),
        ("PassRA", "0;1"),
        ("PassAA", "1;0"),
        ("FailRR", "0;1"),
        ("FailRA", "0;0"),
        ("FailAA", "0;0"),
        ("Missing", "0"),
        ("GT_Failed", "1"),
        ("MaleHet", "0"),
        ("AltAF", "0.5"),
    ]);

    // M1's het is a male het: a failure in FailRA (male side) and MaleHet, left out of
    // AltAF. M2 0/0 and F1 1/1 pass; F2 is missing. AltAF = F1 2 / (M2 1 + F1 2) = 2/3.
    assert_columns(&rows, "2000", &[
        ("PassRR", "1;0"),
        ("PassRA", "0;0"),
        ("PassAA", "0;1"),
        ("FailRR", "0;0"),
        ("FailRA", "1;0"),
        ("FailAA", "0;0"),
        ("Missing", "1"),
        ("GT_Failed", "1"),
        ("MaleHet", "1"),
        ("AltAF", "0.666667"),
    ]);

    // Two alt alleles (C, G); each side lists per-allele counts, collapsed when all equal.
    // M1 1/1 and M2 0/0 pass as males; F1 1/2 is a compound het, appended after the per-allele
    // het counts (the male side gets a 0 there); F2 0/2 is a het for allele 2.
    // AltAF for C = (M1 1 + F1 1) / (1 + 1 + 2 + 2) = 2/6; for G = (F1 1 + F2 1) / 6.
    assert_columns(&rows, "3000", &[
        ("PassRR", "1;0"),
        ("PassRA", "0;0,1,1"),
        ("PassAA", "1,0;0"),
        ("FailRR", "0;0"),
        ("FailRA", "0;0"),
        ("FailAA", "0;0"),
        ("Missing", "0"),
        ("GT_Failed", "0"),
        ("MaleHet", "0"),
        ("AltAF", "0.333333,0.333333"),
    ]);
}

const VCF_META: &str = "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele count in called genotypes\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Alt allele counts\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Alt allele frequencies\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
";
const GRCH38_CONTIGS: &str = "\
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
";

/// DAD is SON's father; both are male. F1 and F2 are unrelated females.
const FAMILY: &str = "\
DAD\tF1\tDAD\t0\t0\t0\t-9
SON\tF1\tSON\tDAD\t0\t0\t-9
F1\tF2\tF1\t0\t0\t1\t-9
F2\tF3\tF2\t0\t0\t1\t-9
";

/// One record for DAD, SON, F1 and F2, every call with DP 30 and GQ 50.
fn record(chrom: &str, pos: u32, alt: &str, gts: [&str; 4]) -> String {
    let cells: Vec<String> = gts.iter().map(|gt| format!("{gt}:30:50")).collect();
    format!("{chrom}\t{pos}\t.\tA\t{alt}\t200\tPASS\t.\tGT:DP:GQ\t{}\n", cells.join("\t"))
}

/// Runs the tool on `records` with `args`; `flash` picks the reader. The outputs are in `dir/out`.
fn run_family(dir: &Path, contigs: &str, records: &[String], flash: bool, args: &[&str]) -> Output {
    let vcf = dir.join("in.vcf.gz");
    let mut writer = noodles_bgzf::io::Writer::new(fs::File::create(&vcf).unwrap());
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\tSON\tF1\tF2\n";
    writer
        .write_all(format!("{VCF_META}{contigs}{columns}{}", records.concat()).as_bytes())
        .unwrap();
    writer.finish().unwrap();
    let fam = dir.join("family.fam");
    fs::write(&fam, FAMILY).unwrap();

    let mut command = Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"));
    command.arg("--vcf").arg(&vcf).arg("--fam-file").arg(&fam);
    if flash {
        command.arg("--flash");
    }
    command
        .args(["--min-dp", "10", "--min-gq", "20", "-o"])
        .arg(dir.join("out"))
        .args(args)
        .output()
        .expect("failed to run gcad_vcf_qc_rust")
}

/// `run_family` on a fresh directory, which must succeed; returns the directory.
fn run_ok(contigs: &str, records: &[String], flash: bool, args: &[&str]) -> tempfile::TempDir {
    let dir = tempdir().unwrap();
    let output = run_family(dir.path(), contigs, records, flash, args);
    assert!(output.status.success(), "{args:?}:\n{}", String::from_utf8_lossy(&output.stderr));
    dir
}

/// The only file in `dir/out` whose name starts with `prefix` and ends with `suffix`.
fn output_file(dir: &Path, prefix: &str, suffix: &str) -> PathBuf {
    let found: Vec<PathBuf> = fs::read_dir(dir.join("out"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            let name = path.file_name().unwrap().to_str().unwrap();
            name.starts_with(prefix) && name.ends_with(suffix)
        })
        .collect();
    assert_eq!(found.len(), 1, "{prefix}*{suffix}: {found:?}");
    found[0].clone()
}

/// summary.snv rows in file order, each a map from column name to value.
fn snv_rows(dir: &Path) -> Vec<HashMap<String, String>> {
    let text = fs::read_to_string(output_file(dir, "summary.snv", ".tsv")).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            let values = line.split('\t').map(str::to_string);
            header.iter().map(|name| name.to_string()).zip(values).collect()
        })
        .collect()
}

/// A son gets no X from his father, so `--chrx` leaves father-son pairs out, but only on chrX.
#[test]
fn father_son_pairs_are_skipped_on_chrx_only() {
    let gts = ["0/0", "1/1", "0/1", "0/0"];
    let records = [record("chr1", 500, "G", gts), record("chrX", 50_000_000, "G", gts)];
    for flash in [true, false] {
        let dir = run_ok(GRCH38_CONTIGS, &records, flash, &["--chrx", "--no-output-vcf"]);
        let rows = snv_rows(dir.path());
        let mendelian: Vec<(&str, &str, &str)> = rows
            .iter()
            .map(|r| (r["CHR"].as_str(), r["Mend_pairs"].as_str(), r["Mend_Incon"].as_str()))
            .collect();
        assert_eq!(mendelian, [("chr1", "1", "1"), ("chrX", "0", "0")], "flash {flash}");
        let errors = fs::read_to_string(output_file(dir.path(), "mendelian_errors", ".tsv")).unwrap();
        assert_eq!(errors.lines().count(), 2, "header and the chr1 error, flash {flash}:\n{errors}");
    }
}

const PAR1_POS: u32 = 1_000_000;
const PAR2_POS: u32 = 155_800_000;
const NON_PAR_POS: u32 = 50_000_000;

/// The same four records at `start` and after it: a male het, a male 1/1 next to a father-son
/// Mendelian error, a male 1/2 at a two-alt site, and a site whose only alt carriers are male hets.
fn par_records(chrom: &str, start: u32) -> Vec<String> {
    vec![
        record(chrom, start, "G", ["0/1", "0/0", "0/1", "0/0"]),
        record(chrom, start + 10, "G", ["0/0", "1/1", "0/1", "0/0"]),
        record(chrom, start + 20, "G,T", ["1/2", "0/1", "0/2", "0/0"]),
        record(chrom, start + 30, "G", ["0/1", "0/1", "0/0", "0/0"]),
    ]
}

/// `summary.snv` lines of a run.
fn snv_lines(dir: &Path) -> Vec<String> {
    let text = fs::read_to_string(output_file(dir, "summary.snv", ".tsv")).unwrap();
    text.lines().skip(1).map(str::to_string).collect()
}

/// With `--par-aware`, PAR records give what a run with neither flag gives, and the rest of chrX
/// gives what `--chrx` gives.
#[test]
fn par_records_count_like_autosomal_ones() {
    for chrom in ["chrX", "X"] {
        let contigs = GRCH38_CONTIGS.replace("chrX", chrom);
        let records: Vec<String> = [PAR1_POS, NON_PAR_POS, PAR2_POS]
            .into_iter()
            .flat_map(|start| par_records(chrom, start))
            .collect();
        for flash in [true, false] {
            let run = |flag: &[&str]| {
                let args: Vec<&str> = flag.iter().copied().chain(["--no-output-vcf"]).collect();
                run_ok(&contigs, &records, flash, &args)
            };
            let (diploid, chrx, par_aware) = (run(&[]), run(&["--chrx"]), run(&["--par-aware"]));
            let (diploid_rows, chrx_rows) = (snv_lines(diploid.path()), snv_lines(chrx.path()));
            let rows = snv_lines(par_aware.path());
            let what = format!("{chrom}, flash {flash}");
            assert_eq!(rows.len(), 12, "{what}");
            assert_eq!(rows[..4], diploid_rows[..4], "PAR1, {what}");
            assert_eq!(rows[4..8], chrx_rows[4..8], "outside the PARs, {what}");
            assert_eq!(rows[8..], diploid_rows[8..], "PAR2, {what}");
            for i in 0..12 {
                assert_ne!(diploid_rows[i], chrx_rows[i], "row {i} must depend on the flag, {what}");
            }

            // PAR1, by hand. The male het is a passing call: AltAF = (DAD 1 + F1 1) / 8.
            let rows = snv_rows(par_aware.path());
            let expect = |row: usize, expected: &[(&str, &str)]| {
                for (column, value) in expected {
                    assert_eq!(rows[row][*column], *value, "row {row} column {column}, {what}");
                }
            };
            expect(0, &[
                ("PassRR", "2"),
                ("PassRA", "2"),
                ("PassAA", "0"),
                ("FailRA", "0"),
                ("GT_Failed", "0"),
                ("MaleHet", "0"),
                ("AltAF", "0.25"),
                ("Mend_pairs", "1"),
                ("Mend_Incon", "0"),
            ]);
            // SON 1/1 with DAD 0/0 is an error in a PAR, where a son has a copy from his father.
            expect(1, &[("Mend_pairs", "1"), ("Mend_Incon", "1"), ("AltAF", "0.375")]);
            // Het counts per alt (0/1: SON, 0/2: F1), then the 1/2 pair: DAD.
            // All three are 1, which the column collapses to a single number.
            expect(2, &[("PassRA", "1"), ("GT_Failed", "0"), ("AltAF", "0.25,0.25")]);
            // Both carriers are male hets: segregating here, monomorphic outside the PARs.
            expect(3, &[("Mono", "0"), ("AltAF", "0.25")]);
            expect(7, &[("Mono", "1"), ("MaleHet", "2"), ("PassRR", "0;2")]);
        }
    }
}

/// GT cells and AN of the masked VCF of a run, per record.
fn masked_vcf(dir: &Path) -> Vec<(String, Vec<String>)> {
    let path = output_file(dir, "masked", ".vcf.gz");
    let mut text = String::new();
    noodles_bgzf::io::Reader::new(fs::File::open(path).unwrap()).read_to_string(&mut text).unwrap();
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let an = fields[7].split(';').find_map(|f| f.strip_prefix("AN=")).unwrap_or("none");
            let gts = fields[9..].iter().map(|cell| cell.split(':').next().unwrap().to_string());
            (an.to_string(), gts.collect())
        })
        .collect()
}

#[test]
fn par_male_het_stays_in_the_masked_vcf() {
    let gts = ["0/1", "0/0", "0/1", "0/0"];
    let records = [record("chrX", PAR1_POS, "G", gts), record("chrX", NON_PAR_POS, "G", gts)];
    for flash in [true, false] {
        let dir = run_ok(GRCH38_CONTIGS, &records, flash, &["--par-aware"]);
        let got = masked_vcf(dir.path());
        assert_eq!(got[0], ("8".to_string(), gts.map(String::from).to_vec()), "PAR1, flash {flash}");
        // DAD's het is masked; SON counts one allele, F1 and F2 two each.
        let masked = ["./.", "0/0", "0/1", "0/0"].map(String::from).to_vec();
        assert_eq!(got[1], ("5".to_string(), masked), "outside the PARs, flash {flash}");
    }
}

#[test]
fn par_aware_with_chrx_is_par_aware() {
    let records = par_records("chrX", PAR1_POS);
    let both = run_ok(GRCH38_CONTIGS, &records, true, &["--chrx", "--par-aware", "--no-output-vcf"]);
    let alone = run_ok(GRCH38_CONTIGS, &records, true, &["--par-aware", "--no-output-vcf"]);
    assert_eq!(snv_lines(both.path()), snv_lines(alone.path()));
}

#[test]
fn par_aware_needs_a_pedigree() {
    let output = Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
        .args(["--vcf", "in.vcf.gz", "--par-aware"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(stderr.contains("--fam-file"), "{stderr}");
}

/// Exit status and stderr of a run on one autosomal-or-chrX record with the given contig lines.
fn run_with_contigs(contigs: &str, chrom: &str, flash: bool, flag: &str) -> (bool, String) {
    let dir = tempdir().unwrap();
    let records = [record(chrom, PAR1_POS, "G", ["0/1", "0/0", "0/1", "0/0"])];
    let output = run_family(dir.path(), contigs, &records, flash, &[flag, "--no-output-vcf"]);
    (output.status.success(), String::from_utf8_lossy(&output.stderr).into_owned())
}

/// The PAR coordinates are GRCh38's, so another build's chrX length stops the run.
#[test]
fn par_aware_checks_the_genome_build() {
    const ASSUMED: &str = "assuming GRCh38";
    for flash in [true, false] {
        for name in ["chrX", "X"] {
            let contigs = format!("##contig=<ID=chr1>\n##contig=<ID={name},length=155270560>\n");
            let (ok, stderr) = run_with_contigs(&contigs, name, flash, "--par-aware");
            assert!(!ok, "GRCh37 {name} must stop the run, flash {flash}");
            assert!(stderr.contains("155270560") && stderr.contains("156040895"), "{stderr}");
            let (ok, stderr) = run_with_contigs(&contigs, name, flash, "--chrx");
            assert!(ok, "--chrx has no build check, flash {flash}:\n{stderr}");
        }

        let (ok, stderr) = run_with_contigs(GRCH38_CONTIGS, "chrX", flash, "--par-aware");
        assert!(ok && !stderr.contains(ASSUMED), "flash {flash}:\n{stderr}");

        let no_length = "##contig=<ID=chr1>\n##contig=<ID=chrX>\n";
        let (ok, stderr) = run_with_contigs(no_length, "chrX", flash, "--par-aware");
        assert!(ok && stderr.contains(ASSUMED), "flash {flash}:\n{stderr}");

        // Any chromosome can be run with the flag: no chrX contig, nothing to check.
        let autosome = "##contig=<ID=chr1,length=248956422>\n";
        let (ok, stderr) = run_with_contigs(autosome, "chr1", flash, "--par-aware");
        assert!(ok && !stderr.contains(ASSUMED), "flash {flash}:\n{stderr}");
        // But chrX records in such a file are of an unknown build.
        let (ok, stderr) = run_with_contigs(autosome, "chrX", flash, "--par-aware");
        assert!(ok && stderr.contains(ASSUMED), "flash {flash}:\n{stderr}");
    }

    // No contig lines at all: the build is unknown (htslib wants contig lines, so flash only).
    let (ok, stderr) = run_with_contigs("", "chrX", true, "--par-aware");
    assert!(ok && stderr.contains(ASSUMED), "{stderr}");
}

#[test]
fn chrx_alone_warns_about_the_pars() {
    for flash in [true, false] {
        let (ok, stderr) = run_with_contigs(GRCH38_CONTIGS, "chrX", flash, "--chrx");
        assert!(ok && stderr.contains("use --par-aware"), "flash {flash}:\n{stderr}");
        let (ok, stderr) = run_with_contigs(GRCH38_CONTIGS, "chrX", flash, "--par-aware");
        assert!(ok && !stderr.contains("use --par-aware"), "flash {flash}:\n{stderr}");
    }
}

/// The SAV reader takes the same flag: tests/data/chrx_par.sav holds `par_records` at PAR1_POS,
/// NON_PAR_POS and PAR2_POS (written from this file's VCF with `sav import --phasing none`).
#[test]
fn par_aware_with_sav_input() {
    let records: Vec<String> = [PAR1_POS, NON_PAR_POS, PAR2_POS]
        .into_iter()
        .flat_map(|start| par_records("chrX", start))
        .collect();
    for flag in ["--par-aware", "--chrx"] {
        let from_vcf = run_ok(GRCH38_CONTIGS, &records, true, &[flag, "--no-output-vcf"]);
        let dir = tempdir().unwrap();
        let fam = dir.path().join("family.fam");
        fs::write(&fam, FAMILY).unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_gcad_vcf_qc_rust"))
            .arg("--sav")
            .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/chrx_par.sav"))
            .arg("--fam-file")
            .arg(&fam)
            .args([flag, "--min-dp", "10", "--min-gq", "20", "--no-output-vcf", "-o"])
            .arg(dir.path().join("out"))
            .output()
            .unwrap();
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(snv_lines(dir.path()), snv_lines(from_vcf.path()), "{flag}");
    }
}
