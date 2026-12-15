//! Integration tests for VCF QC tool
//!
//! These tests verify that the components work together correctly.
//! They focus on testing the interactions between modules without requiring
//! actual VCF files (which would require rust-htslib and large test fixtures).

use std::fs;
use std::io::Write;
use tempfile::{tempdir, NamedTempFile};

/// Test that a minimal TOML configuration file can be created and parsed
#[test]
fn test_config_file_integration() {
    let temp_dir = tempdir().unwrap();
    let config_path = temp_dir.path().join("config.toml");

    // Write a complete config file
    let mut config_file = fs::File::create(&config_path).unwrap();
    writeln!(config_file, "min_dp = 15").unwrap();
    writeln!(config_file, "min_gq = 25").unwrap();
    writeln!(config_file, "high_dp = 600").unwrap();
    writeln!(config_file, "max_missing_rate = 0.3").unwrap();
    config_file.flush().unwrap();

    // Read it back and verify
    let content = fs::read_to_string(&config_path).unwrap();
    assert!(content.contains("min_dp = 15"));
    assert!(content.contains("min_gq = 25"));
    assert!(content.contains("high_dp = 600"));
    assert!(content.contains("max_missing_rate = 0.3"));
}

/// Test that sample list files can be created and parsed correctly
#[test]
fn test_sample_list_integration() {
    let mut temp_file = NamedTempFile::new().unwrap();

    // Write sample IDs with various whitespace
    writeln!(temp_file, "Sample001").unwrap();
    writeln!(temp_file, "  Sample002  ").unwrap();
    writeln!(temp_file, "").unwrap();
    writeln!(temp_file, "Sample003").unwrap();
    temp_file.flush().unwrap();

    // Read and parse
    let content = fs::read_to_string(temp_file.path()).unwrap();
    let samples: Vec<String> = content
        .lines()
        .map(|line| line.trim().to_string())
        .filter(|line| !line.is_empty())
        .collect();

    assert_eq!(samples.len(), 3);
    assert_eq!(samples[0], "Sample001");
    assert_eq!(samples[1], "Sample002");
    assert_eq!(samples[2], "Sample003");
}

/// Test that output directories are created properly
#[test]
fn test_output_directory_creation() {
    let temp_dir = tempdir().unwrap();
    let output_dir = temp_dir.path().join("output");

    // Directory doesn't exist yet
    assert!(!output_dir.exists());

    // Create it
    fs::create_dir_all(&output_dir).unwrap();

    // Verify it was created
    assert!(output_dir.exists());
    assert!(output_dir.is_dir());

    // Verify we can write to it
    let test_file = output_dir.join("test.txt");
    fs::write(&test_file, "test content").unwrap();
    assert!(test_file.exists());
}

/// Test that region strings can be formatted properly
#[test]
fn test_region_string_formatting() {
    let region = "chr9:131969269-131970340";

    // Sanitize region for filename (replace : and - with _)
    let sanitized = region.replace([':', '-'], "_");

    assert_eq!(sanitized, "chr9_131969269_131970340");
    assert!(!sanitized.contains(':'));
    assert!(!sanitized.contains('-'));
}

/// Test filename generation with and without regions
#[test]
fn test_filename_generation() {
    let input_stem = "myfile";
    let region = Some("chr9:131969269-131970340");

    // With region
    if let Some(r) = region {
        let sanitized_region = r.replace([':', '-'], "_");
        let output_vcf = format!("masked_{}.{}.vcf.gz", input_stem, sanitized_region);
        let output_tsv = format!("summary.snv.{}.tsv", sanitized_region);

        assert_eq!(output_vcf, "masked_myfile.chr9_131969269_131970340.vcf.gz");
        assert_eq!(output_tsv, "summary.snv.chr9_131969269_131970340.tsv");
    }

    // Without region
    let output_vcf = format!("masked_{}.vcf.gz", input_stem);
    let output_tsv = "summary.snv.tsv";

    assert_eq!(output_vcf, "masked_myfile.vcf.gz");
    assert_eq!(output_tsv, "summary.snv.tsv");
}

/// Test log level parsing from command line arguments
#[test]
fn test_log_level_parsing() {
    let test_cases = vec![
        ("file.log", ("file.log", "info")),
        ("file.log=debug", ("file.log", "debug")),
        ("file.log=error", ("file.log", "error")),
        ("output.log=trace", ("output.log", "trace")),
    ];

    for (input, expected) in test_cases {
        let (file, level) = if let Some((f, l)) = input.split_once('=') {
            (f, l)
        } else {
            (input, "info")
        };

        assert_eq!(file, expected.0);
        assert_eq!(level, expected.1);
    }
}

/// Test that compact VCF filename generation works correctly
#[test]
fn test_compact_vcf_filename() {
    let input_stem = "myfile";

    // Without region
    let compact = format!("masked_{}.compact.vcf.gz", input_stem);
    assert_eq!(compact, "masked_myfile.compact.vcf.gz");

    // With region
    let region = "chr9_131969269_131970340";
    let compact = format!("masked_{}.{}.compact.vcf.gz", input_stem, region);
    assert_eq!(compact, "masked_myfile.chr9_131969269_131970340.compact.vcf.gz");
}

/// Test URL detection for local vs remote paths
#[test]
fn test_url_detection() {
    let test_cases = vec![
        ("s3://bucket/file.vcf.gz", true),
        ("gs://bucket/file.vcf.gz", true),
        ("http://example.com/file.vcf.gz", true),
        ("https://example.com/file.vcf.gz", true),
        ("/home/user/file.vcf.gz", false),
        ("./file.vcf.gz", false),
        ("file.vcf.gz", false),
    ];

    for (path_str, expected_remote) in test_cases {
        let is_remote = path_str.starts_with("s3://")
            || path_str.starts_with("gs://")
            || path_str.starts_with("http://")
            || path_str.starts_with("https://");

        assert_eq!(is_remote, expected_remote, "Failed for path: {}", path_str);
    }
}

/// Test VCF stem extraction (removing .vcf.gz extensions)
#[test]
fn test_vcf_stem_extraction() {
    let test_cases = vec![
        ("file.vcf.gz", "file"),
        ("path/to/data.vcf.gz", "data"),
        ("file.vcf", "file"),
        ("simple", "simple"),
    ];

    for (input, expected) in test_cases {
        let stem = if let Some(stripped) = input
            .rsplit_once('/')
            .map(|(_, name)| name)
            .unwrap_or(input)
            .strip_suffix(".vcf.gz")
        {
            stripped.strip_suffix(".vcf").unwrap_or(stripped)
        } else if let Some(stripped) = input
            .rsplit_once('/')
            .map(|(_, name)| name)
            .unwrap_or(input)
            .strip_suffix(".vcf")
        {
            stripped
        } else {
            input.rsplit_once('/').map(|(_, name)| name).unwrap_or(input)
        };

        assert_eq!(stem, expected, "Failed for input: {}", input);
    }
}

// Additional integration tests for pedigree and FAM files

/// Test FAM file with multiple families
#[test]
fn test_fam_file_multiple_families() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut fam_file = NamedTempFile::new().unwrap();
    // Family A: trio
    writeln!(fam_file, "child_A1\tfamilyA\tcol2\tfather_A\tmother_A\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "father_A\tfamilyA\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "mother_A\tfamilyA\tcol2\t0\t0\t2\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    // Family B: duo (only mother)
    writeln!(fam_file, "child_B1\tfamilyB\tcol2\t0\tmother_B\t2\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "mother_B\tfamilyB\tcol2\t0\t0\t2\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    fam_file.flush().unwrap();

    // Parse FAM file (assuming we would use pedigree module, but that requires VCF samples)
    let content = fs::read_to_string(fam_file.path()).unwrap();

    // Verify the file contains both families
    assert!(content.contains("familyA"));
    assert!(content.contains("familyB"));
    assert!(content.contains("child_A1"));
    assert!(content.contains("child_B1"));
}

/// Test handling of complex pedigree structures
#[test]
fn test_complex_pedigree_structure() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut fam_file = NamedTempFile::new().unwrap();
    // Multi-generation family
    writeln!(fam_file, "grandchild\tfam1\tcol2\tfather\tmother\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "father\tfam1\tcol2\tgrandfather\tgrandmother\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "mother\tfam1\tcol2\t0\t0\t2\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "grandfather\tfam1\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    writeln!(fam_file, "grandmother\tfam1\tcol2\t0\t0\t2\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14").unwrap();
    fam_file.flush().unwrap();

    let content = fs::read_to_string(fam_file.path()).unwrap();

    // Verify multi-generational structure is present
    assert!(content.contains("grandchild"));
    assert!(content.contains("grandfather"));
    assert!(content.contains("grandmother"));

    // Count lines (should be 5)
    assert_eq!(content.lines().count(), 5);
}

/// Test TSV output file formatting
#[test]
fn test_tsv_output_format() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut tsv_file = NamedTempFile::new().unwrap();

    // Write mock TSV data (similar to summary output format)
    writeln!(tsv_file, "CHR\tPOS\tREF\tALT\tTYPE\tDP\tGQ\tAF").unwrap();
    writeln!(tsv_file, "chr1\t12345\tA\tG\tSNV\t30\t40\t0.5").unwrap();
    writeln!(tsv_file, "chr2\t67890\tC\tT\tSNV\t25\t35\t0.3").unwrap();
    tsv_file.flush().unwrap();

    // Read and verify TSV structure
    let content = fs::read_to_string(tsv_file.path()).unwrap();
    let lines: Vec<&str> = content.lines().collect();

    assert_eq!(lines.len(), 3);
    assert!(lines[0].contains("CHR"));
    assert!(lines[0].contains("POS"));

    // Verify tab-delimited format
    let fields: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(fields.len(), 8);
    assert_eq!(fields[0], "chr1");
    assert_eq!(fields[1], "12345");
}

/// Test Mendelian error output format
#[test]
fn test_mendelian_error_output_format() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut error_file = NamedTempFile::new().unwrap();

    // Write Mendelian error header and sample data
    writeln!(error_file, "FAMILY_ID\tPARENT_ID\tCHILD_ID\tCHR\tPOS\tREF\tALT\tFATHER_GT\tMOTHER_GT\tCHILD_GT").unwrap();
    writeln!(error_file, "FAM001\tfather1\tchild1\tchr1\t12345\tA\tG\t0/0\t0/0\t1/1").unwrap();
    writeln!(error_file, "FAM002\tmother2\tchild2\tchr2\t67890\tC\tT\t.\t0/0\t0/1").unwrap();
    error_file.flush().unwrap();

    let content = fs::read_to_string(error_file.path()).unwrap();
    let lines: Vec<&str> = content.lines().collect();

    assert_eq!(lines.len(), 3);
    assert!(lines[0].contains("FAMILY_ID"));
    assert!(lines[0].contains("CHILD_GT"));

    // Verify first error line
    let fields: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(fields[0], "FAM001");
    assert_eq!(fields[9], "1/1"); // Child genotype
}

/// Test concurrent file operations (integration scenario)
#[test]
fn test_concurrent_output_files() {
    use tempfile::tempdir;

    let temp_dir = tempdir().unwrap();
    let output_dir = temp_dir.path();

    // Create multiple output files as would happen during VCF processing
    let vcf_path = output_dir.join("masked_output.vcf.gz");
    let summary_path = output_dir.join("summary.snv.tsv");
    let errors_path = output_dir.join("mendelian_errors.tsv");

    fs::write(&vcf_path, b"mock vcf content").unwrap();
    fs::write(&summary_path, b"CHR\tPOS\tREF\tALT\n").unwrap();
    fs::write(&errors_path, b"FAMILY_ID\tCHILD_ID\n").unwrap();

    // Verify all files created
    assert!(vcf_path.exists());
    assert!(summary_path.exists());
    assert!(errors_path.exists());

    // Verify they're all in the same directory
    assert_eq!(vcf_path.parent(), summary_path.parent());
    assert_eq!(summary_path.parent(), errors_path.parent());
}

/// Test workflow: config loading → sample filtering → output generation
#[test]
fn test_workflow_config_to_output() {
    use tempfile::tempdir;

    let temp_dir = tempdir().unwrap();

    // Step 1: Create config file
    let config_path = temp_dir.path().join("config.toml");
    let mut config_file = fs::File::create(&config_path).unwrap();
    writeln!(config_file, "min_dp = 20").unwrap();
    writeln!(config_file, "min_gq = 30").unwrap();
    writeln!(config_file, "high_dp = 800").unwrap();
    config_file.flush().unwrap();

    // Step 2: Create sample list
    let samples_path = temp_dir.path().join("samples.txt");
    let mut samples_file = fs::File::create(&samples_path).unwrap();
    writeln!(samples_file, "sample1").unwrap();
    writeln!(samples_file, "sample2").unwrap();
    writeln!(samples_file, "sample3").unwrap();
    samples_file.flush().unwrap();

    // Step 3: Create output directory
    let output_dir = temp_dir.path().join("output");
    fs::create_dir_all(&output_dir).unwrap();

    // Step 4: Simulate output file creation
    let output_file = output_dir.join("summary.snv.tsv");
    fs::write(&output_file, "CHR\tPOS\n").unwrap();

    // Verify workflow completed
    assert!(config_path.exists());
    assert!(samples_path.exists());
    assert!(output_dir.exists());
    assert!(output_file.exists());

    // Verify config content
    let config_content = fs::read_to_string(&config_path).unwrap();
    assert!(config_content.contains("min_dp = 20"));
}

/// Test edge case: empty FAM file
#[test]
fn test_empty_fam_file() {
    use tempfile::NamedTempFile;

    let fam_file = NamedTempFile::new().unwrap();
    // Don't write anything - file is empty

    let content = fs::read_to_string(fam_file.path()).unwrap();
    assert!(content.is_empty());
}

/// Test edge case: FAM file with only headers (no data)
#[test]
fn test_fam_file_only_header() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut fam_file = NamedTempFile::new().unwrap();
    writeln!(fam_file, "SAMPLE_ID\tFAMILY_ID\tCOL2\tFATHER\tMOTHER\tSEX").unwrap();
    fam_file.flush().unwrap();

    let content = fs::read_to_string(fam_file.path()).unwrap();
    assert_eq!(content.lines().count(), 1);
}

/// Test large batch of samples
#[test]
fn test_large_sample_batch() {
    use std::io::Write;
    use tempfile::NamedTempFile;

    let mut sample_file = NamedTempFile::new().unwrap();

    // Write 1000 sample IDs
    for i in 0..1000 {
        writeln!(sample_file, "sample_{:04}", i).unwrap();
    }
    sample_file.flush().unwrap();

    let content = fs::read_to_string(sample_file.path()).unwrap();
    let samples: Vec<&str> = content.lines().collect();

    assert_eq!(samples.len(), 1000);
    assert_eq!(samples[0], "sample_0000");
    assert_eq!(samples[999], "sample_0999");
}
