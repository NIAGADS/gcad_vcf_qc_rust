use anyhow::{bail, Context, Result};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Read;
use std::path::Path;

/// Sex assumed for samples absent from the FAM file or with an unparseable sex code:
/// female (diploid), so their genotypes are processed without hemizygous chrX handling
pub const DEFAULT_SEX: u8 = 1;

/// Represents a single sample with pedigree information and Mendelian error counters
/// Note: sample_id is stored as the HashMap key in Pedigree, not duplicated here
#[derive(Debug, Clone)]
pub struct PedigreeSample {
    pub family_id: String,
    pub father_id: Option<String>,
    pub mother_id: Option<String>,
    /// Sex: 0=male, 1=female
    pub sex: u8,
    /// Number of parent-child pairs checked for Mendelian errors
    pub mend_pairs: u32,
    /// Mendelian errors with one valid parent
    pub mend_errors_vp1: u32,
    /// Mendelian errors with two valid parents (trios)
    pub mend_errors_vp2: u32,
}

impl PedigreeSample {
    pub fn new(_sample_id: String, family_id: String, father_id: Option<String>, mother_id: Option<String>, sex: u8) -> Self {
        Self {
            family_id,
            father_id,
            mother_id,
            sex,
            mend_pairs: 0,
            mend_errors_vp1: 0,
            mend_errors_vp2: 0,
        }
    }

    /// Check if this sample has at least one parent defined
    #[cfg(test)]
    pub fn has_parents(&self) -> bool {
        self.father_id.is_some() || self.mother_id.is_some()
    }
}

/// Pre-computed child-parent relationship using indices (no HashMap lookups needed)
#[derive(Debug, Clone, Copy)]
pub struct ChildRelation {
    /// Child's index in VCF sample array
    pub child_idx: usize,
    /// Father's index in VCF sample array (if present)
    pub father_idx: Option<usize>,
    /// Mother's index in VCF sample array (if present)
    pub mother_idx: Option<usize>,
}

/// Names accepted for the family column in a header-layout pedigree, in priority order
const FAMILY_COLUMN_NAMES: [&str; 4] = ["ADSP_FamID", "FamID", "FID", "family_id"];

/// Column positions of a pedigree file, found by header names or fixed (headerless layout)
struct FamColumns {
    sample: usize,
    family: usize,
    father: usize,
    mother: usize,
    sex: usize,
    /// True when the file has a header row
    header: bool,
    /// Header names of the chosen columns (SampleID, family, father, mother, sex), for the log line
    names: Vec<String>,
}

impl FamColumns {
    fn describe(&self) -> String {
        if self.header {
            format!("header layout (columns {})", self.names.join(", "))
        } else {
            "headerless layout (columns 1, 2, 4, 5, 6)".to_string()
        }
    }
}

/// Clean a first-line field: drop a leading BOM and surrounding whitespace, then one pair of
/// surrounding double quotes (R's `write.table` quotes header names by default)
fn clean_header_field(field: &str) -> &str {
    let f = field.trim_start_matches('\u{feff}').trim();
    f.strip_prefix('"').and_then(|f| f.strip_suffix('"')).unwrap_or(f)
}

/// Normalise a header field for comparison: cleaned and lowercased
fn normalize_header_field(field: &str) -> String {
    clean_header_field(field).to_lowercase()
}

/// Words that mark a first line as a header attempt (normalised, lowercase)
const HEADER_WORDS: [&str; 8] =
    ["sampleid", "sex", "father", "mother", "adsp_famid", "famid", "fid", "family_id"];

/// Distinct header words a first line needs to be a header attempt: one could be a data value
/// (a role column saying `Father`), while every misnamed header seen has at least two
const MIN_HEADER_WORDS: usize = 2;

/// Decide from the first line whether the file has a header row; if so, locate the columns
fn detect_columns(first_line: &str) -> Result<FamColumns> {
    let fields: Vec<&str> = first_line.split('\t').collect();
    let normalized: Vec<String> = fields.iter().map(|f| normalize_header_field(f)).collect();
    let has = |name: &str| normalized.iter().any(|f| f == name);

    // A first line with fewer than two distinct header words is headerless data
    if HEADER_WORDS.iter().filter(|w| has(w)).count() < MIN_HEADER_WORDS {
        return Ok(FamColumns {
            sample: 0,
            family: 1,
            father: 3,
            mother: 4,
            sex: 5,
            header: false,
            names: Vec::new(),
        });
    }

    let listing = || {
        fields.iter().map(|f| clean_header_field(f)).collect::<Vec<_>>().join(", ")
    };
    // Position of a required column; errors if it is absent or appears twice
    let find = |label: &str, candidates: &[&str]| -> Result<(usize, String)> {
        for cand in candidates {
            let key = cand.to_lowercase();
            let hits: Vec<usize> = normalized.iter().enumerate()
                .filter(|(_, f)| **f == key).map(|(i, _)| i).collect();
            match hits.len() {
                0 => continue,
                1 => {
                    let name = clean_header_field(fields[hits[0]]).to_string();
                    return Ok((hits[0], name));
                }
                _ => bail!("FAM file header has column '{}' more than once (header fields: {})", cand, listing()),
            }
        }
        bail!("FAM file header has no '{}' column (header fields: {})", label, listing())
    };

    let (sample, n_sample) = find("SampleID", &["SampleID"])?;
    let family_label = FAMILY_COLUMN_NAMES.join("/");
    let (family, n_family) = find(&family_label, &FAMILY_COLUMN_NAMES)?;
    let (father, n_father) = find("father", &["father"])?;
    let (mother, n_mother) = find("mother", &["mother"])?;
    let (sex, n_sex) = find("sex", &["sex"])?;

    Ok(FamColumns {
        sample, family, father, mother, sex,
        header: true,
        names: vec![n_sample, n_family, n_father, n_mother, n_sex],
    })
}

/// Largest pedigree file read, before and after gzip decompression: far above any real pedigree
/// (a 100k-sample file is a few MB), so a mistaken `--fam-file` such as a VCF stops early
const MAX_FAM_BYTES: u64 = 1 << 30;

/// Read a pedigree file into memory in one pass (works for pipes), decompressing gzip
fn read_fam_bytes(fam_path: &Path) -> Result<Vec<u8>> {
    read_fam_bytes_capped(fam_path, MAX_FAM_BYTES)
}

fn size_label(bytes: u64) -> String {
    if bytes >= 1 << 20 { format!("{} MiB", bytes >> 20) } else { format!("{bytes} bytes") }
}

/// `read_fam_bytes` with the size cap as a parameter
fn read_fam_bytes_capped(fam_path: &Path, limit: u64) -> Result<Vec<u8>> {
    let file = File::open(fam_path)
        .with_context(|| format!("Failed to open FAM file: {}", fam_path.display()))?;
    let mut bytes = Vec::new();
    file.take(limit.saturating_add(1))
        .read_to_end(&mut bytes)
        .with_context(|| format!("Failed to read FAM file: {}", fam_path.display()))?;
    if bytes.len() as u64 > limit {
        bail!(
            "FAM file {} is larger than {}; it does not look like a pedigree file",
            fam_path.display(), size_label(limit)
        );
    }
    if bytes.starts_with(&[0x1F, 0x8B]) {
        let mut text = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .take(limit.saturating_add(1))
            .read_to_end(&mut text)
            .with_context(|| format!("Failed to decompress gzip FAM file: {}", fam_path.display()))?;
        if text.len() as u64 > limit {
            bail!(
                "gzip FAM file {} decompresses to more than {}; it does not look like a pedigree file",
                fam_path.display(), size_label(limit)
            );
        }
        bytes = text;
    }
    Ok(bytes)
}

/// Turn CRLF and lone CR line endings into LF; text with only LF is returned unchanged
fn normalize_line_endings(bytes: Vec<u8>) -> Vec<u8> {
    if !bytes.contains(&b'\r') {
        return bytes;
    }
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\r' {
            out.push(b'\n');
            if bytes.get(i + 1) == Some(&b'\n') {
                i += 1;
            }
        } else {
            out.push(bytes[i]);
        }
        i += 1;
    }
    out
}

/// Represents pedigree information for all samples in a study
#[derive(Debug)]
pub struct Pedigree {
    /// Map of sample ID to pedigree information
    samples: HashMap<String, PedigreeSample>,
    /// Map of sample ID to index in VCF sample list
    sample_indices: HashMap<String, usize>,
    /// List of children who have at least one parent in the dataset
    children: Vec<String>,
    /// Set of all sample IDs present in VCF for quick lookup
    vcf_samples: HashSet<String>,
    /// Pre-computed child-parent relationships using indices (for fast iteration)
    child_relations: Vec<ChildRelation>,
}

impl Pedigree {
    /// Parse a FAM file and create a Pedigree structure
    ///
    /// Two layouts are accepted (tab-delimited; extra columns are ignored):
    ///
    /// - Header layout: the first line has at least two different field names out of
    ///   `SampleID`, `sex`, `father`, `mother` and the family names (compared case-insensitively,
    ///   trimmed, ignoring a leading UTF-8 BOM and surrounding double quotes); one alone may be a
    ///   data value, so that line is read as data. Columns are then found by name:
    ///   `SampleID`; family = first present of `ADSP_FamID`, `FamID`, `FID`,
    ///   `family_id`; `father`; `mother`; `sex`. All five are required. Fields are trimmed.
    /// - Headerless layout (at least 6 columns, by position):
    ///   - Column 0: SampleID
    ///   - Column 1: family id
    ///   - Column 3: father ("0" or empty means no father)
    ///   - Column 4: mother ("0" or empty means no mother)
    ///   - Column 5: sex (0=male, 1=female)
    ///
    /// The file is read once into memory (so a pipe or process substitution works) and
    /// decompressed first when it is gzip. `.xlsx`, `.xls` and UTF-16 files are errors, and so
    /// is a file over 1 GiB, before or after decompression.
    ///
    /// It is an error when rows were read but none of the pedigree samples is in the VCF.
    ///
    /// For samples present in the VCF, sex must be `0` or `1` and a sample may appear on
    /// several rows only if the rows are identical; otherwise this returns an error. Rows for
    /// samples not in the VCF keep the lenient behaviour (unparseable sex becomes
    /// `DEFAULT_SEX`, last row wins).
    pub fn from_fam_file(fam_path: &Path, vcf_samples: &[String]) -> Result<Self> {
        let bytes = read_fam_bytes(fam_path)?;
        Self::from_fam_bytes(fam_path, bytes, vcf_samples)
    }

    /// Parse FAM file contents already in memory; `fam_path` is only used in messages
    fn from_fam_bytes(fam_path: &Path, bytes: Vec<u8>, vcf_samples: &[String]) -> Result<Self> {
        // Sniff for formats that are not tab-separated text
        if bytes.starts_with(b"PK\x03\x04") {
            bail!(
                "FAM file {} looks like an .xlsx (zip) file; export the sheet as tab-separated text",
                fam_path.display()
            );
        }
        if bytes.starts_with(&[0xD0, 0xCF, 0x11, 0xE0]) {
            bail!(
                "FAM file {} looks like an .xls (Excel 97-2003) file; export the sheet as tab-separated text",
                fam_path.display()
            );
        }
        if bytes.starts_with(&[0xFF, 0xFE]) || bytes.starts_with(&[0xFE, 0xFF]) {
            bail!(
                "FAM file {} looks like UTF-16 text; save/export it as tab-separated UTF-8 text",
                fam_path.display()
            );
        }

        // Every line ends at LF (CR-only files exist, and the csv reader counts only LF in
        // its line numbers), so error messages give the right line
        let bytes = normalize_line_endings(bytes);

        // The first line decides between header and headerless layout
        let first_end = bytes.iter().position(|&b| b == b'\n').unwrap_or(bytes.len());
        let first_line = String::from_utf8_lossy(&bytes[..first_end]);
        let columns = detect_columns(&first_line)?;

        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(columns.header)
            .flexible(columns.header)
            .from_reader(&bytes[..]);

        let vcf_sample_set: HashSet<String> = vcf_samples.iter().cloned().collect();
        let mut samples: HashMap<String, PedigreeSample> = HashMap::new();
        // Line of each VCF sample's row, for duplicate detection (VCF samples only)
        let mut vcf_row_lines: HashMap<String, u64> = HashMap::new();
        let mut bad_sex: Vec<(u64, String, String)> = Vec::new();
        let mut rows_read = 0usize;

        // Used columns in slot order: SampleID, family, father, mother, sex
        let used = [columns.sample, columns.family, columns.father, columns.mother, columns.sex];
        const SLOT_LABELS: [&str; 5] = ["SampleID", "family", "father", "mother", "sex"];
        let max_index = used.into_iter().max().unwrap();

        for result in reader.byte_records() {
            let record = result
                .with_context(|| format!("Failed to parse FAM file {}", fam_path.display()))?;
            let line = record.position().map(|p| p.line()).unwrap_or(0);

            if columns.header {
                if record.len() <= max_index {
                    bail!(
                        "FAM file {} line {} has {} fields but the header needs at least {}",
                        fam_path.display(), line, record.len(), max_index + 1
                    );
                }
            } else if record.len() < 6 {
                // Ensure we have at least 6 columns (indices 0-5)
                log::warn!("FAM file line {} has fewer than 6 columns, skipping", line);
                continue;
            }
            rows_read += 1;

            // Only the five used fields are decoded (strictly); other columns may hold any bytes.
            // Header-layout fields are trimmed; headerless fields are as written (only sex is trimmed)
            let field = |slot: usize| -> Result<&str> {
                let idx = used[slot];
                let v = std::str::from_utf8(record.get(idx).unwrap()).map_err(|_| {
                    let column = if columns.header {
                        format!("'{}'", columns.names[slot])
                    } else {
                        format!("{} ({})", idx + 1, SLOT_LABELS[slot])
                    };
                    anyhow::anyhow!(
                        "FAM file {} line {}, column {}: not valid UTF-8; save the file as UTF-8 text",
                        fam_path.display(), line, column
                    )
                })?;
                Ok(if columns.header { v.trim() } else { v })
            };
            let sample_id = field(0)?.to_string();
            let family_id = field(1)?.to_string();
            let father_str = field(2)?;
            let mother_str = field(3)?;
            let sex_str = field(4)?.trim();

            // Convert "0" to None for missing parents
            let father_id = if father_str == "0" || father_str.is_empty() {
                None
            } else {
                Some(father_str.to_string())
            };

            let mother_id = if mother_str == "0" || mother_str.is_empty() {
                None
            } else {
                Some(mother_str.to_string())
            };

            let in_vcf = vcf_sample_set.contains(&sample_id);

            // Parse sex: 0=male, 1=female
            let sex = if in_vcf {
                match sex_str {
                    "0" => 0,
                    "1" => 1,
                    _ => {
                        bad_sex.push((line, sample_id, sex_str.to_string()));
                        continue;
                    }
                }
            } else {
                sex_str.parse::<u8>().unwrap_or(DEFAULT_SEX)
            };

            if in_vcf {
                if let Some(prev_line) = vcf_row_lines.get(&sample_id) {
                    let prev = &samples[&sample_id];
                    if prev.family_id == family_id
                        && prev.father_id == father_id
                        && prev.mother_id == mother_id
                        && prev.sex == sex
                    {
                        continue;
                    }
                    bail!(
                        "FAM file lists sample '{}' twice with different values (lines {} and {})",
                        sample_id, prev_line, line
                    );
                }
                vcf_row_lines.insert(sample_id.clone(), line);
            }

            let ped_sample = PedigreeSample::new(sample_id.clone(), family_id, father_id, mother_id, sex);
            samples.insert(sample_id, ped_sample);
        }

        if !bad_sex.is_empty() {
            let shown: Vec<String> = bad_sex.iter().take(5)
                .map(|(line, id, v)| format!("line {}: sample '{}' has sex '{}'", line, id, v))
                .collect();
            bail!(
                "FAM file has {} row(s) for VCF samples whose sex is not 0 (male) or 1 (female); first {}: {}",
                bad_sex.len(), shown.len(), shown.join("; ")
            );
        }

        if rows_read == 0 {
            bail!(
                "no pedigree rows read from {}; expected a tab-separated file (with a SampleID/sex header row, or at least 6 columns per row)",
                fam_path.display()
            );
        }

        let (mut males, mut females) = (0usize, 0usize);
        for (_, ped_sample) in samples.iter().filter(|(id, _)| vcf_sample_set.contains(*id)) {
            if ped_sample.sex == 0 { males += 1 } else { females += 1 }
        }
        let in_vcf_count = males + females;
        if in_vcf_count == 0 {
            bail!(
                "None of the {} pedigree samples in {} is in the VCF; check that the SampleID column matches the VCF sample names",
                rows_read, fam_path.display()
            );
        }

        let mut pedigree = Self {
            samples,
            sample_indices: HashMap::new(),
            children: Vec::new(),
            vcf_samples: HashSet::new(),
            child_relations: Vec::new(),
        };
        pedigree.set_samples(vcf_samples.iter().enumerate());
        log::info!(
            "Pedigree {}: {}, {} rows, {} samples in the VCF ({} male, {} female), {} children with parents in the VCF",
            fam_path.display(), columns.describe(), rows_read, in_vcf_count, males, females, pedigree.children.len()
        );
        Ok(pedigree)
    }

    /// Set the samples being processed, as (index into the per-sample arrays, sample ID). Children
    /// and parents are looked up among these only. `from_fam_file` sets all samples of the VCF; call
    /// this again when only some of them are processed (`--sample-list`).
    pub fn set_samples<'a>(&mut self, samples: impl Iterator<Item = (usize, &'a String)> + Clone) {
        self.sample_indices = samples.clone().map(|(idx, id)| (id.clone(), idx)).collect();
        self.vcf_samples = self.sample_indices.keys().cloned().collect();

        // Children with at least one parent among the samples, in sample order
        self.children.clear();
        self.child_relations.clear();
        for (child_idx, child_id) in samples {
            let Some(ped_sample) = self.samples.get(child_id) else { continue };
            let index_of = |parent: &Option<String>| {
                parent.as_ref().and_then(|id| self.sample_indices.get(id).copied())
            };
            let father_idx = index_of(&ped_sample.father_id);
            let mother_idx = index_of(&ped_sample.mother_id);
            if father_idx.is_some() || mother_idx.is_some() {
                self.children.push(child_id.clone());
                self.child_relations.push(ChildRelation { child_idx, father_idx, mother_idx });
            }
        }
    }

    /// Get list of children who have at least one parent in the dataset
    pub fn get_children_with_parents(&self) -> &[String] {
        &self.children
    }

    /// Get pre-computed child-parent relationships (indices, no HashMap lookups)
    /// This is much faster for iteration in hot loops.
    pub fn get_child_relations(&self) -> &[ChildRelation] {
        &self.child_relations
    }

    /// Get child ID by index (for error reporting)
    pub fn get_child_id(&self, relation_idx: usize) -> Option<&str> {
        self.children.get(relation_idx).map(|s| s.as_str())
    }

    /// Get father ID for a given child (if exists and is in VCF)
    pub fn get_father(&self, child_id: &str) -> Option<&str> {
        self.samples.get(child_id)
            .and_then(|s| s.father_id.as_deref())
            .filter(|f| self.vcf_samples.contains(*f))
    }

    /// Get mother ID for a given child (if exists and is in VCF)
    pub fn get_mother(&self, child_id: &str) -> Option<&str> {
        self.samples.get(child_id)
            .and_then(|s| s.mother_id.as_deref())
            .filter(|m| self.vcf_samples.contains(*m))
    }

    /// Get VCF sample index for a given sample ID
    pub fn get_sample_index(&self, sample_id: &str) -> Option<usize> {
        self.sample_indices.get(sample_id).copied()
    }

    /// Get mutable reference to a sample's pedigree information
    pub fn get_sample_mut(&mut self, sample_id: &str) -> Option<&mut PedigreeSample> {
        self.samples.get_mut(sample_id)
    }

    /// Get reference to a sample's pedigree information
    pub fn get_sample(&self, sample_id: &str) -> Option<&PedigreeSample> {
        self.samples.get(sample_id)
    }

    /// Get family ID for a given sample
    pub fn get_family_id(&self, sample_id: &str) -> Option<&str> {
        self.samples.get(sample_id).map(|s| s.family_id.as_str())
    }

    /// Check if a sample is male (sex == 0)
    pub fn is_male(&self, sample_id: &str) -> bool {
        self.samples.get(sample_id)
            .map(|s| s.sex == 0)
            .unwrap_or(false)
    }

    /// Build a vector of sex codes indexed by VCF sample order.
    /// Returns (sex_by_index, not_in_pedigree_count) where:
    /// - sex_by_index: Vec<u8> with sex for each VCF sample (0=male, 1=female)
    /// - not_in_pedigree_count: number of samples not in pedigree
    ///
    /// Samples not in pedigree are treated as female (1) for chrX processing.
    pub fn build_sex_index(&self, vcf_samples: &[String]) -> (Vec<u8>, usize) {
        let mut sex_vec = Vec::with_capacity(vcf_samples.len());
        let mut not_in_pedigree_count = 0;

        for sample_id in vcf_samples {
            if let Some(ped_sample) = self.samples.get(sample_id) {
                sex_vec.push(ped_sample.sex);
            } else {
                // Sample not in pedigree - treat as female (diploid)
                not_in_pedigree_count += 1;
                sex_vec.push(DEFAULT_SEX);
            }
        }

        (sex_vec, not_in_pedigree_count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn test_pedigree_sample_creation() {
        let sample = PedigreeSample::new(
            "child1".to_string(),
            "fam1".to_string(),
            Some("father1".to_string()),
            Some("mother1".to_string()),
            0, // male
        );

        // Note: sample_id is stored in the Pedigree HashMap key, not in the struct
        assert_eq!(sample.family_id, "fam1");
        assert_eq!(sample.father_id, Some("father1".to_string()));
        assert_eq!(sample.mother_id, Some("mother1".to_string()));
        assert_eq!(sample.sex, 0);
        assert!(sample.has_parents());
        assert_eq!(sample.mend_pairs, 0);
        assert_eq!(sample.mend_errors_vp1, 0);
        assert_eq!(sample.mend_errors_vp2, 0);
    }

    #[test]
    fn test_pedigree_sample_no_parents() {
        let sample = PedigreeSample::new(
            "founder1".to_string(),
            "fam1".to_string(),
            None,
            None,
            1, // female
        );

        assert!(!sample.has_parents());
    }

    #[test]
    fn test_fam_file_parsing() -> Result<()> {
        // Create a temporary FAM file
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "mother1\tfam1\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "father1".to_string(), "mother1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        assert_eq!(pedigree.get_children_with_parents().len(), 1);
        assert_eq!(pedigree.get_children_with_parents()[0], "child1");

        Ok(())
    }

    #[test]
    fn test_get_parents() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "mother1\tfam1\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "father1".to_string(), "mother1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        assert_eq!(pedigree.get_father("child1"), Some("father1"));
        assert_eq!(pedigree.get_mother("child1"), Some("mother1"));
        assert_eq!(pedigree.get_father("father1"), None);
        assert_eq!(pedigree.get_mother("mother1"), None);

        Ok(())
    }

    #[test]
    fn test_sample_indices() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "father1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        assert_eq!(pedigree.get_sample_index("child1"), Some(0));
        assert_eq!(pedigree.get_sample_index("father1"), Some(1));
        assert_eq!(pedigree.get_sample_index("nonexistent"), None);

        Ok(())
    }

    #[test]
    fn test_parent_not_in_vcf() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        // Only child1 and father1 in VCF, mother1 is missing
        let vcf_samples = vec!["child1".to_string(), "father1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        // Mother is not in VCF, so get_mother should return None
        assert_eq!(pedigree.get_father("child1"), Some("father1"));
        assert_eq!(pedigree.get_mother("child1"), None);

        Ok(())
    }

    #[test]
    fn test_get_sample() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "father1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        // Test get_sample for existing sample
        let sample = pedigree.get_sample("child1");
        assert!(sample.is_some());
        let sample = sample.unwrap();
        assert_eq!(sample.family_id, "fam1");
        assert_eq!(sample.sex, 0);
        assert!(sample.has_parents());

        // Test get_sample for non-existent sample
        assert!(pedigree.get_sample("nonexistent").is_none());

        Ok(())
    }

    #[test]
    fn test_get_sample_mut() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string()];
        let mut pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        // Test get_sample_mut and modify counters
        let sample = pedigree.get_sample_mut("child1");
        assert!(sample.is_some());
        let sample = sample.unwrap();
        assert_eq!(sample.mend_pairs, 0);
        assert_eq!(sample.mend_errors_vp1, 0);

        // Modify the sample
        sample.mend_pairs = 10;
        sample.mend_errors_vp1 = 2;
        sample.mend_errors_vp2 = 1;

        // Verify changes persisted
        let sample = pedigree.get_sample("child1").unwrap();
        assert_eq!(sample.mend_pairs, 10);
        assert_eq!(sample.mend_errors_vp1, 2);
        assert_eq!(sample.mend_errors_vp2, 1);

        // Test for non-existent sample
        assert!(pedigree.get_sample_mut("nonexistent").is_none());

        Ok(())
    }

    #[test]
    fn test_get_family_id() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfamily_A\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "child2\tfamily_B\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "child2".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        assert_eq!(pedigree.get_family_id("child1"), Some("family_A"));
        assert_eq!(pedigree.get_family_id("child2"), Some("family_B"));
        assert_eq!(pedigree.get_family_id("nonexistent"), None);

        Ok(())
    }

    #[test]
    fn test_fam_file_consistent_field_counts() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        // All lines must have same number of fields for CSV parser
        // Test with multiple families, all with 15 columns
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "child2\tfam2\tcol2\t0\t0\t1\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "child2".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        // Both should parse successfully
        let child1 = pedigree.get_sample("child1");
        assert!(child1.is_some());
        assert_eq!(child1.unwrap().sex, 0);
        assert_eq!(child1.unwrap().family_id, "fam1");

        let child2 = pedigree.get_sample("child2");
        assert!(child2.is_some());
        assert_eq!(child2.unwrap().sex, 1);
        assert_eq!(child2.unwrap().family_id, "fam2");

        Ok(())
    }

    #[test]
    fn test_fam_file_invalid_sex_is_error() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        // Invalid sex value "X" for a VCF sample is an error
        writeln!(fam_file, "child1\tfam1\tcol2\t0\t0\tX\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string()];
        let err = Pedigree::from_fam_file(fam_file.path(), &vcf_samples).unwrap_err().to_string();
        assert!(err.contains("child1") && err.contains("'X'"), "{err}");

        Ok(())
    }

    #[test]
    fn test_fam_file_empty_parent_strings() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        // Empty strings for parents should be treated as None
        writeln!(fam_file, "child1\tfam1\tcol2\t\t\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        let sample = pedigree.get_sample("child1").unwrap();
        assert_eq!(sample.father_id, None);
        assert_eq!(sample.mother_id, None);
        assert!(!sample.has_parents());

        Ok(())
    }

    #[test]
    fn test_fam_file_child_not_in_vcf() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\tmother1\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        // Only father1 in VCF, child1 is not
        let vcf_samples = vec!["father1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        // child1 has parents but is not in VCF, so should not be in children list
        assert_eq!(pedigree.get_children_with_parents().len(), 0);

        // But child1 should still be in the samples map
        assert!(pedigree.get_sample("child1").is_some());

        Ok(())
    }

    #[test]
    fn test_pedigree_sample_one_parent() -> Result<()> {
        let mut fam_file = NamedTempFile::new()?;
        writeln!(fam_file, "child1\tfam1\tcol2\tfather1\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        writeln!(fam_file, "father1\tfam1\tcol2\t0\t0\t0\tcol6\tcol7\tcol8\tcol9\tcol10\tcol11\tcol12\tcol13\tcol14")?;
        fam_file.flush()?;

        let vcf_samples = vec!["child1".to_string(), "father1".to_string()];
        let pedigree = Pedigree::from_fam_file(fam_file.path(), &vcf_samples)?;

        let sample = pedigree.get_sample("child1").unwrap();
        assert!(sample.has_parents()); // Has father
        assert_eq!(sample.mother_id, None);
        assert_eq!(pedigree.get_father("child1"), Some("father1"));
        assert_eq!(pedigree.get_mother("child1"), None);

        Ok(())
    }

    // ---- Header layout, error handling and format sniffing ----

    fn write_bytes(bytes: &[u8]) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        f.write_all(bytes).unwrap();
        f.flush().unwrap();
        f
    }

    fn ids(list: &[&str]) -> Vec<String> {
        list.iter().map(|s| s.to_string()).collect()
    }

    fn load(text: &str, vcf: &[&str]) -> Result<Pedigree> {
        let f = write_bytes(text.as_bytes());
        Pedigree::from_fam_file(f.path(), &ids(vcf))
    }

    fn load_err(text: &str, vcf: &[&str]) -> String {
        format!("{:#}", load(text, vcf).unwrap_err())
    }

    /// Relations as (child, father, mother) index tuples, sorted
    fn relation_tuples(p: &Pedigree) -> Vec<(usize, Option<usize>, Option<usize>)> {
        let mut v: Vec<_> = p.get_child_relations().iter()
            .map(|r| (r.child_idx, r.father_idx, r.mother_idx)).collect();
        v.sort();
        v
    }

    #[test]
    fn header_layout_reads_by_name() -> Result<()> {
        let text = "SUBJID\tsex\tmother\tSampleID\tRound\tADSP_FamID\tfather\n\
                    x1\t0\tm1\tc1\tR1\tF1\tf1\n\
                    x2\t0\t0\tf1\tR1\tF1\t0\n\
                    x3\t1\t0\tm1\tR1\tF1\t0\n";
        let p = load(text, &["c1", "f1", "m1"])?;
        assert_eq!(p.get_father("c1"), Some("f1"));
        assert_eq!(p.get_mother("c1"), Some("m1"));
        assert_eq!(p.get_family_id("c1"), Some("F1"));
        assert!(p.is_male("c1") && p.is_male("f1") && !p.is_male("m1"));
        assert_eq!(p.get_children_with_parents(), ["c1".to_string()]);
        Ok(())
    }

    #[test]
    fn header_and_legacy_give_same_pedigree() -> Result<()> {
        let legacy = "c1\tF1\t0\tf1\tm1\t0\n\
                      f1\tF1\t0\t0\t0\t0\n\
                      m1\tF1\t0\t0\t0\t1\n\
                      c2\tF2\t0\tf2\tm2\t1\n\
                      f2\tF2\t0\t0\t0\t0\n\
                      m2\tF2\t0\t0\t0\t1\n";
        let header = "SampleID\tFamID\tx\tfather\tmother\tsex\n\
                      c1\tF1\t0\tf1\tm1\t0\n\
                      f1\tF1\t0\t0\t0\t0\n\
                      m1\tF1\t0\t0\t0\t1\n\
                      c2\tF2\t0\tf2\tm2\t1\n\
                      f2\tF2\t0\t0\t0\t0\n\
                      m2\tF2\t0\t0\t0\t1\n";
        let vcf = ["m2", "c1", "f1", "m1", "c2", "f2"];
        let a = load(legacy, &vcf)?;
        let b = load(header, &vcf)?;
        assert_eq!(relation_tuples(&a), relation_tuples(&b));
        assert_eq!(a.get_child_relations().len(), 2);
        assert_eq!(a.build_sex_index(&ids(&vcf)), b.build_sex_index(&ids(&vcf)));
        for id in vcf {
            assert_eq!(a.get_family_id(id), b.get_family_id(id));
            assert!(a.get_family_id(id).is_some());
        }
        Ok(())
    }

    #[test]
    fn header_names_are_case_insensitive_and_trimmed() -> Result<()> {
        let text = " sampleid \tFID\tFATHER\tMother\tSEX \nc1\tF1\tf1\t0\t1\nf1\tF1\t0\t0\t0\n";
        let p = load(text, &["c1", "f1"])?;
        assert_eq!(p.get_father("c1"), Some("f1"));
        assert_eq!(p.get_family_id("c1"), Some("F1"));
        assert!(!p.is_male("c1"));
        Ok(())
    }

    #[test]
    fn family_column_priority() -> Result<()> {
        let text = "SampleID\tFamID\tADSP_FamID\tfather\tmother\tsex\nc1\tother\tF1\t0\t0\t1\n";
        let p = load(text, &["c1"])?;
        assert_eq!(p.get_family_id("c1"), Some("F1"));
        Ok(())
    }

    #[test]
    fn missing_required_column_is_error() {
        let err = load_err("SampleID\tFID\tfather\tsex\nc1\tF1\t0\t1\n", &["c1"]);
        assert!(err.contains("mother"), "{err}");
        assert!(err.contains("SampleID, FID, father, sex"), "{err}");
    }

    #[test]
    fn duplicate_header_column_is_error() {
        let err = load_err("SampleID\tFID\tfather\tmother\tsex\tsex\nc1\tF1\t0\t0\t1\t1\n", &["c1"]);
        assert!(err.contains("sex") && err.contains("more than once"), "{err}");
    }

    #[test]
    fn header_short_row_is_error() {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nc2\tF1\t0\n";
        let err = load_err(text, &["c1", "c2"]);
        assert!(err.contains("line 3"), "{err}");
    }

    #[test]
    fn bad_sex_value_is_error() {
        let text = "SampleID\tFID\tfather\tmother\tsex\n\
                    a\tF\t0\t0\tNA\nb\tF\t0\t0\tdrop\nc\tF\t0\t0\t2\nd\tF\t0\t0\t1\n";
        let err = load_err(text, &["a", "b", "c", "d"]);
        assert!(err.contains("3 row(s)"), "{err}");
        assert!(err.contains("line 2") && err.contains("'NA'"), "{err}");
        assert!(err.contains("line 3") && err.contains("'drop'"), "{err}");
        assert!(err.contains("line 4") && err.contains("'2'"), "{err}");
    }

    #[test]
    fn bad_sex_outside_vcf_is_ignored() -> Result<()> {
        let text = "SampleID\tFID\tfather\tmother\tsex\n\
                    a\tF\t0\t0\tNA\nb\tF\t0\t0\tdrop\nc\tF\t0\t0\t2\nd\tF\t0\t0\t1\n";
        let p = load(text, &["d"])?;
        assert_eq!(p.get_sample("a").unwrap().sex, DEFAULT_SEX);
        assert_eq!(p.get_sample("d").unwrap().sex, 1);
        Ok(())
    }

    #[test]
    fn header_with_bom_and_crlf_reads_like_clean() -> Result<()> {
        let clean = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\tf1\tm1\t0\nf1\tF1\t0\t0\t0\nm1\tF1\t0\t0\t1\n";
        let dirty = "\u{feff}SampleID\tFID\tfather\tmother\tsex\r\nc1\tF1\tf1\tm1\t0 \r\nf1\tF1\t0\t0\t0\r\nm1\tF1\t0\t0\t1\r\n";
        let vcf = ["c1", "f1", "m1"];
        let a = load(clean, &vcf)?;
        let b = load(dirty, &vcf)?;
        assert_eq!(relation_tuples(&a), relation_tuples(&b));
        assert_eq!(a.build_sex_index(&ids(&vcf)), b.build_sex_index(&ids(&vcf)));
        assert_eq!(b.get_family_id("c1"), Some("F1"));
        assert_eq!(b.get_father("c1"), Some("f1"));
        Ok(())
    }

    #[test]
    fn header_with_cr_only_line_endings_reads_like_clean() -> Result<()> {
        let clean = "SUBJID\tSampleID\tRound\tADSP_FamID\tfather\tmother\tsex\n\
                     s1\tc1\tR1\tF1\tf1\tm1\t0\n\
                     s2\tf1\tR1\tF1\t0\t0\t0\n\
                     s3\tm1\tR1\tF1\t0\t0\t1\n";
        let cr_only = clean.replace('\n', "\r");
        let vcf = ["c1", "f1", "m1"];
        let a = load(clean, &vcf)?;
        let b = load(&cr_only, &vcf)?;
        assert_eq!(relation_tuples(&a), relation_tuples(&b));
        assert_eq!(relation_tuples(&b).len(), 1);
        assert_eq!(a.build_sex_index(&ids(&vcf)), b.build_sex_index(&ids(&vcf)));
        assert_eq!(b.get_family_id("c1"), Some("F1"));
        Ok(())
    }

    #[test]
    fn headerless_with_cr_only_line_endings_reads_like_clean() -> Result<()> {
        let clean = "c1\tF1\t0\tf1\tm1\t0\nf1\tF1\t0\t0\t0\t0\nm1\tF1\t0\t0\t0\t1\n";
        let cr_only = clean.replace('\n', "\r");
        let vcf = ["c1", "f1", "m1"];
        let a = load(clean, &vcf)?;
        let b = load(&cr_only, &vcf)?;
        assert_eq!(relation_tuples(&a), relation_tuples(&b));
        assert_eq!(relation_tuples(&b).len(), 1);
        assert_eq!(a.build_sex_index(&ids(&vcf)), b.build_sex_index(&ids(&vcf)));
        Ok(())
    }

    #[test]
    fn xlsx_file_is_error() {
        let f = write_bytes(b"PK\x03\x04\x14\x00\x06\x00rest of a zip");
        let err = Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err().to_string();
        assert!(err.contains("looks like an .xlsx"), "{err}");
        assert!(err.contains("tab-separated"), "{err}");
    }

    #[test]
    fn utf16_file_is_error() {
        let mut bytes = vec![0xFF, 0xFE];
        for u in "SampleID\tFID\tfather\tmother\tsex\n".encode_utf16() {
            bytes.extend_from_slice(&u.to_le_bytes());
        }
        let f = write_bytes(&bytes);
        let err = Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err().to_string();
        assert!(err.contains("UTF-16"), "{err}");
        assert!(err.contains("tab-separated"), "{err}");
    }

    #[test]
    fn comma_separated_file_is_error() {
        let text = "SampleID,FamID,father,mother,sex\nc1,F1,0,0,1\nc2,F1,0,0,0\n";
        let err = load_err(text, &["c1", "c2"]);
        assert!(err.contains("no pedigree rows read"), "{err}");
        assert!(err.contains("tab-separated"), "{err}");
    }

    #[test]
    fn empty_file_is_error() {
        let err = load_err("", &["c1"]);
        assert!(err.contains("no pedigree rows read"), "{err}");
    }

    #[test]
    fn conflicting_duplicate_is_error() {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nx\tF1\t0\t0\t1\nc1\tF1\t0\t0\t0\n";
        let err = load_err(text, &["c1"]);
        assert!(err.contains("c1") && err.contains("lines 2 and 4"), "{err}");
    }

    #[test]
    fn identical_duplicate_is_accepted() -> Result<()> {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\tf1\t0\t1\nc1\tF1\tf1\t0\t1\nf1\tF1\t0\t0\t0\n";
        let p = load(text, &["c1", "f1"])?;
        assert_eq!(p.get_father("c1"), Some("f1"));
        assert_eq!(p.get_children_with_parents(), ["c1".to_string()]);
        Ok(())
    }

    #[test]
    fn duplicate_outside_vcf_last_row_wins() -> Result<()> {
        let text = "SampleID\tFID\tfather\tmother\tsex\nz\tF1\t0\t0\t1\nz\tF2\t0\t0\t0\nc1\tF1\t0\t0\t1\n";
        let p = load(text, &["c1"])?;
        assert_eq!(p.get_family_id("z"), Some("F2"));
        Ok(())
    }

    #[test]
    fn legacy_sex_value_is_trimmed() -> Result<()> {
        let p = load("c1\tF1\tx\t0\t0\t 0\n", &["c1"])?;
        assert!(p.is_male("c1"));
        Ok(())
    }

    // ---- Final-review fixes: quoted/partial headers, non-seekable and gzip input, CR lines, non-UTF-8 ----

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(bytes).unwrap();
        enc.finish().unwrap()
    }

    fn load_bytes(bytes: &[u8], vcf: &[&str]) -> Result<Pedigree> {
        let f = write_bytes(bytes);
        Pedigree::from_fam_file(f.path(), &ids(vcf))
    }

    const CLEAN_HEADER: &str =
        "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\tf1\tm1\t0\nf1\tF1\t0\t0\t0\nm1\tF1\t0\t0\t1\n";
    const CLEAN_HEADERLESS: &str =
        "c1\tF1\t0\tf1\tm1\t0\nf1\tF1\t0\t0\t0\t0\nm1\tF1\t0\t0\t0\t1\n";

    fn assert_same_trio(p: &Pedigree) {
        let vcf = ids(&["c1", "f1", "m1"]);
        assert_eq!(relation_tuples(p), vec![(0, Some(1), Some(2))]);
        assert_eq!(p.build_sex_index(&vcf).0, vec![0, 0, 1]);
        assert_eq!(p.get_family_id("c1"), Some("F1"));
    }

    #[test]
    fn quoted_header_reads_like_unquoted() -> Result<()> {
        let quoted = "\"SampleID\"\t\"FID\"\t\"father\"\t\"mother\"\t\"sex\"\t\"affected\"\n\
                      \"c1\"\t\"F1\"\t\"f1\"\t\"m1\"\t\"0\"\t\"1\"\n\
                      \"f1\"\t\"F1\"\t\"0\"\t\"0\"\t\"0\"\t\"1\"\n\
                      \"m1\"\t\"F1\"\t\"0\"\t\"0\"\t\"1\"\t\"1\"\n";
        let p = load(quoted, &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn header_with_misnamed_sex_column_is_error() {
        let err = load_err("SampleID\tFID\tfather\tmother\tGender\naa\tF1\t0\t0\t1\n", &["aa"]);
        assert!(err.contains("no 'sex' column"), "{err}");
        assert!(err.contains("SampleID, FID, father, mother, Gender"), "{err}");
    }

    #[test]
    fn header_with_misnamed_sampleid_column_is_error() {
        let err = load_err("FID\tIID\tfather\tmother\tsex\nF1\tc1\t0\t0\t1\n", &["c1"]);
        assert!(err.contains("no 'SampleID' column"), "{err}");
        assert!(err.contains("FID, IID, father, mother, sex"), "{err}");
    }

    #[test]
    fn first_line_without_header_words_is_headerless_data() -> Result<()> {
        let p = load("c1\tF1\t0\tf1\tm1\t0\nf1\tF1\t0\t0\t0\t0\n", &["c1", "f1"])?;
        assert_eq!(p.get_father("c1"), Some("f1"));
        Ok(())
    }

    #[test]
    fn one_distinct_header_word_in_first_row_is_headerless_data() -> Result<()> {
        // Ignored role columns whose first values are the same header word, in two spellings
        let text = "DAD1\tF1\t0\t0\t0\t0\tFather\tfather\n\
                    MOM1\tF1\t0\t0\t0\t1\tMother\tmother\n\
                    KID1\tF1\t0\tDAD1\tMOM1\t0\tChild\tchild\n";
        let p = load(text, &["DAD1", "MOM1", "KID1"])?;
        assert_eq!(p.get_father("KID1"), Some("DAD1"));
        assert_eq!(p.get_mother("KID1"), Some("MOM1"));
        assert!(p.is_male("DAD1") && !p.is_male("MOM1") && p.is_male("KID1"));
        Ok(())
    }

    #[test]
    fn two_distinct_header_words_make_a_header_attempt() {
        // A PLINK-style header has only FID and SEX of the known names: still reported
        let err = load_err("IID\tFID\tPAT\tMAT\tSEX\tPHENO\nc1\tF1\t0\t0\t1\t-9\n", &["c1"]);
        assert!(err.contains("no 'SampleID' column"), "{err}");
        assert!(err.contains("IID, FID, PAT, MAT, SEX, PHENO"), "{err}");
    }

    #[test]
    fn file_over_the_size_cap_is_error() {
        let f = write_bytes(&[b'a'; 101]);
        let err = format!("{:#}", read_fam_bytes_capped(f.path(), 100).unwrap_err());
        assert!(err.contains("larger than 100 bytes"), "{err}");
        assert!(err.contains("does not look like a pedigree file"), "{err}");
        assert!(err.contains(&f.path().display().to_string()), "{err}");
    }

    #[test]
    fn file_at_the_size_cap_reads() -> Result<()> {
        let f = write_bytes(&[b'a'; 100]);
        assert_eq!(read_fam_bytes_capped(f.path(), 100)?.len(), 100);
        Ok(())
    }

    #[test]
    fn gzip_over_the_size_cap_once_decompressed_is_error() {
        let packed = gzip(&[b'a'; 1000]);
        assert!(packed.len() < 100);
        let f = write_bytes(&packed);
        let err = format!("{:#}", read_fam_bytes_capped(f.path(), 100).unwrap_err());
        assert!(err.contains("decompresses to more than 100 bytes"), "{err}");
        assert!(err.contains("does not look like a pedigree file"), "{err}");
    }

    #[cfg(unix)]
    fn load_through_fifo(bytes: Vec<u8>, vcf: &[&str]) -> Result<Pedigree> {
        let dir = tempfile::tempdir().unwrap();
        let fifo = dir.path().join("pedigree.fifo");
        assert!(std::process::Command::new("mkfifo").arg(&fifo).status().unwrap().success());
        let writer_path = fifo.clone();
        let writer = std::thread::spawn(move || {
            let mut f = File::create(writer_path).unwrap();
            f.write_all(&bytes).unwrap();
        });
        let result = Pedigree::from_fam_file(&fifo, &ids(vcf));
        writer.join().unwrap();
        result
    }

    #[cfg(unix)]
    #[test]
    fn headerless_file_reads_through_a_pipe() -> Result<()> {
        let p = load_through_fifo(CLEAN_HEADERLESS.as_bytes().to_vec(), &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn header_file_reads_through_a_pipe() -> Result<()> {
        let p = load_through_fifo(CLEAN_HEADER.as_bytes().to_vec(), &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn gzipped_headerless_file_reads_like_plain() -> Result<()> {
        let p = load_bytes(&gzip(CLEAN_HEADERLESS.as_bytes()), &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn gzipped_header_file_reads_like_plain() -> Result<()> {
        let p = load_bytes(&gzip(CLEAN_HEADER.as_bytes()), &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn multi_member_gzip_reads_all_members() -> Result<()> {
        let (head, tail) = CLEAN_HEADER.split_at(CLEAN_HEADER.find("f1\tF1").unwrap());
        let mut bytes = gzip(head.as_bytes());
        bytes.extend(gzip(tail.as_bytes()));
        let p = load_bytes(&bytes, &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn corrupt_gzip_error_names_file_and_gzip() {
        let f = write_bytes(&[0x1F, 0x8B, 0x08, 0x00, 0xFF, 0xFF, 0xFF]);
        let err = format!("{:#}", Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err());
        assert!(err.contains("gzip") && err.contains(&f.path().display().to_string()), "{err}");
    }

    #[test]
    fn xls_file_is_error() {
        let f = write_bytes(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1, 0, 0]);
        let err = Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err().to_string();
        assert!(err.contains("looks like an .xls (Excel 97-2003) file"), "{err}");
        assert!(err.contains("tab-separated"), "{err}");
    }

    #[test]
    fn cr_only_header_short_row_reports_its_line() {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nc2\tF1\t0\n".replace('\n', "\r");
        let err = load_err(&text, &["c1", "c2"]);
        assert!(err.contains("line 3"), "{err}");
    }

    #[test]
    fn cr_only_conflicting_duplicate_reports_its_lines() {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nx\tF1\t0\t0\t1\nc1\tF1\t0\t0\t0\n"
            .replace('\n', "\r");
        let err = load_err(&text, &["c1"]);
        assert!(err.contains("lines 2 and 4"), "{err}");
    }

    #[test]
    fn mixed_line_endings_report_correct_lines() {
        let text = "SampleID\tFID\tfather\tmother\tsex\r\nc1\tF1\t0\t0\t1\rx\tF1\t0\t0\t1\nc1\tF1\t0\t0\t0\r\n";
        let err = load_err(text, &["c1"]);
        assert!(err.contains("lines 2 and 4"), "{err}");
    }

    #[test]
    fn non_utf8_byte_in_ignored_column_is_accepted() -> Result<()> {
        let mut bytes = b"SampleID\tsite\tFID\tfather\tmother\tsex\n".to_vec();
        bytes.extend_from_slice(b"c1\tMontr\xe9al\tF1\tf1\tm1\t0\n");
        bytes.extend_from_slice(b"f1\tx\tF1\t0\t0\t0\nm1\tx\tF1\t0\t0\t1\n");
        let p = load_bytes(&bytes, &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn non_utf8_byte_in_ignored_column_is_accepted_headerless() -> Result<()> {
        let mut bytes = b"c1\tF1\tMontr\xe9al\tf1\tm1\t0\n".to_vec();
        bytes.extend_from_slice(b"f1\tF1\t0\t0\t0\t0\nm1\tF1\t0\t0\t0\t1\n");
        let p = load_bytes(&bytes, &["c1", "f1", "m1"])?;
        assert_same_trio(&p);
        Ok(())
    }

    #[test]
    fn non_utf8_byte_in_sampleid_is_error() {
        let mut bytes = b"SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\n".to_vec();
        bytes.extend_from_slice(b"Jos\xe9\tF1\t0\t0\t1\n");
        let f = write_bytes(&bytes);
        let err = format!("{:#}", Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err());
        assert!(err.contains(&f.path().display().to_string()), "{err}");
        assert!(err.contains("line 3") && err.contains("SampleID"), "{err}");
        assert!(err.contains("save the file as UTF-8 text"), "{err}");
    }

    #[test]
    fn non_utf8_byte_in_headerless_used_column_names_column_number() {
        let mut bytes = b"c1\tF1\t0\t0\t0\t1\n".to_vec();
        bytes.extend_from_slice(b"c2\tF\xe9\t0\t0\t0\t1\n");
        let err = load_err_bytes(&bytes, &["c1"]);
        assert!(err.contains("line 2") && err.contains("column 2"), "{err}");
        assert!(err.contains("save the file as UTF-8 text"), "{err}");
    }

    fn load_err_bytes(bytes: &[u8], vcf: &[&str]) -> String {
        format!("{:#}", load_bytes(bytes, vcf).unwrap_err())
    }

    #[test]
    fn parse_error_context_names_the_file() {
        // The headerless reader is not flexible: a row with another field count is a csv error
        let text = "c1\tF1\t0\t0\t0\t1\nc2\tF1\t0\t0\t0\t1\textra\n";
        let f = write_bytes(text.as_bytes());
        let err = format!("{:#}", Pedigree::from_fam_file(f.path(), &ids(&["c1"])).unwrap_err());
        assert!(err.contains("Failed to parse FAM file"), "{err}");
        assert!(err.contains(&f.path().display().to_string()), "{err}");
    }

    #[test]
    fn header_short_row_error_names_the_file() {
        let text = "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nc2\tF1\t0\n";
        let f = write_bytes(text.as_bytes());
        let err = format!("{:#}", Pedigree::from_fam_file(f.path(), &ids(&["c1", "c2"])).unwrap_err());
        assert!(err.contains(&f.path().display().to_string()) && err.contains("line 3"), "{err}");
    }

    #[test]
    fn pedigree_with_no_sample_in_the_vcf_is_error() {
        for text in [
            "SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nc2\tF1\t0\t0\t0\n",
            "c1\tF1\t0\t0\t0\t1\nc2\tF1\t0\t0\t0\t0\n",
        ] {
            let f = write_bytes(text.as_bytes());
            let err = format!("{:#}", Pedigree::from_fam_file(f.path(), &ids(&["z1", "z2", "z3"])).unwrap_err());
            let want = format!(
                "None of the 2 pedigree samples in {} is in the VCF; check that the SampleID column matches the VCF sample names",
                f.path().display()
            );
            assert_eq!(err, want);
        }
    }

    #[test]
    fn pedigree_with_one_sample_in_the_vcf_is_accepted() -> Result<()> {
        let p = load("SampleID\tFID\tfather\tmother\tsex\nc1\tF1\t0\t0\t1\nc2\tF1\t0\t0\t0\n", &["c2", "z1"])?;
        assert!(p.is_male("c2"));
        Ok(())
    }
}
