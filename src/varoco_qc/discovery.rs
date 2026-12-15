//! Discovery of the companion Parquet files written by `varoco-export --enable-qc`.

use anyhow::{bail, Context, Result};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

const COMPANION_SUFFIX: &str = ".qc.parquet";
const SHARD_INFIX: &str = ".shard_";

/// Returns the QC companion files for `vcf_path`, in the order they must be read.
///
/// A non-empty `explicit` list is returned as given. Otherwise the companions are
/// looked up beside the VCF: either a single `<vcf>.qc.parquet`, or a contiguous
/// run `<vcf>.shard_<i>.qc.parquet` starting at 0 and read in numeric order.
/// Finding both forms, a gap in the shard ids, an empty file or no companion at
/// all is an error.
pub fn discover(vcf_path: &Path, explicit: &[PathBuf]) -> Result<Vec<PathBuf>> {
    if !explicit.is_empty() {
        for path in explicit {
            check_non_empty(path)?;
        }
        return Ok(explicit.to_vec());
    }

    let file_name = vcf_path
        .file_name()
        .context("VCF path has no file name")?
        .to_string_lossy()
        .into_owned();
    let dir = match vcf_path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };

    let single = dir.join(format!("{file_name}{COMPANION_SUFFIX}"));
    let shard_prefix = format!("{file_name}{SHARD_INFIX}");
    let mut shards: BTreeMap<u64, PathBuf> = BTreeMap::new();
    for entry in std::fs::read_dir(dir)
        .with_context(|| format!("failed to read directory {}", dir.display()))?
    {
        let entry = entry?;
        let name = entry.file_name();
        let name = name.to_string_lossy();
        let shard_id = name
            .strip_prefix(shard_prefix.as_str())
            .and_then(|rest| rest.strip_suffix(COMPANION_SUFFIX))
            .and_then(parse_shard_id);
        if let Some(id) = shard_id {
            shards.insert(id, entry.path());
        }
    }

    let shard_pattern = dir.join(format!("{file_name}.shard_<i>{COMPANION_SUFFIX}"));
    match (single.is_file(), shards.is_empty()) {
        (true, false) => bail!(
            "found both {} and {} beside {}; keep only one form",
            single.display(),
            shard_pattern.display(),
            vcf_path.display()
        ),
        (true, true) => {
            check_non_empty(&single)?;
            Ok(vec![single])
        }
        (false, true) => bail!(
            "no QC companion found beside {}; looked for {} and {}",
            vcf_path.display(),
            single.display(),
            shard_pattern.display()
        ),
        (false, false) => {
            let mut ordered = Vec::with_capacity(shards.len());
            for (expected, (id, path)) in (0u64..).zip(shards) {
                if id != expected {
                    bail!(
                        "QC shard companions beside {} are not contiguous: missing {}{}{}",
                        vcf_path.display(),
                        shard_prefix,
                        expected,
                        COMPANION_SUFFIX
                    );
                }
                check_non_empty(&path)?;
                ordered.push(path);
            }
            Ok(ordered)
        }
    }
}

/// Parses a shard id, accepting only the canonical decimal spelling so that
/// each id maps to exactly one file name (`"01"` and `"+1"` are rejected).
fn parse_shard_id(text: &str) -> Option<u64> {
    let id: u64 = text.parse().ok()?;
    (id.to_string() == text).then_some(id)
}

fn check_non_empty(path: &Path) -> Result<()> {
    let len = std::fs::metadata(path)
        .with_context(|| format!("cannot read QC companion {}", path.display()))?
        .len();
    if len == 0 {
        bail!("QC companion {} is empty", path.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn touch(dir: &Path, name: &str) -> PathBuf {
        let path = dir.join(name);
        std::fs::write(&path, b"x").unwrap();
        path
    }

    fn names(paths: &[PathBuf]) -> Vec<String> {
        paths
            .iter()
            .map(|p| p.file_name().unwrap().to_string_lossy().into_owned())
            .collect()
    }

    #[test]
    fn single_companion_found() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        let companion = touch(dir.path(), "x.vcf.gz.qc.parquet");
        assert_eq!(discover(&vcf, &[]).unwrap(), vec![companion]);
    }

    #[test]
    fn shards_in_numeric_order() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        for i in 0..=10 {
            touch(dir.path(), &format!("x.vcf.gz.shard_{i}.qc.parquet"));
        }
        let found = discover(&vcf, &[]).unwrap();
        assert_eq!(
            names(&found),
            (0..=10)
                .map(|i| format!("x.vcf.gz.shard_{i}.qc.parquet"))
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn shard_gap_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        for i in [0, 1, 3] {
            touch(dir.path(), &format!("x.vcf.gz.shard_{i}.qc.parquet"));
        }
        let err = discover(&vcf, &[]).unwrap_err().to_string();
        assert!(err.contains("shard_2"), "{err}");
    }

    #[test]
    fn both_forms_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        touch(dir.path(), "x.vcf.gz.qc.parquet");
        touch(dir.path(), "x.vcf.gz.shard_0.qc.parquet");
        let err = discover(&vcf, &[]).unwrap_err().to_string();
        assert!(err.contains("both"), "{err}");
    }

    #[test]
    fn none_found_lists_tried_paths() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        let err = discover(&vcf, &[]).unwrap_err().to_string();
        assert!(err.contains("x.vcf.gz.qc.parquet"), "{err}");
        assert!(err.contains("x.vcf.gz.shard_<i>.qc.parquet"), "{err}");
    }

    #[test]
    fn zero_byte_file_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        std::fs::write(dir.path().join("x.vcf.gz.shard_0.qc.parquet"), b"").unwrap();
        let err = discover(&vcf, &[]).unwrap_err().to_string();
        assert!(err.contains("x.vcf.gz.shard_0.qc.parquet"), "{err}");
    }

    #[test]
    fn explicit_list_kept_in_given_order() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        let a = touch(dir.path(), "a.qc.parquet");
        let b = touch(dir.path(), "b.qc.parquet");
        // A shard next to the VCF would make discovery fail; it must not be consulted.
        touch(dir.path(), "x.vcf.gz.shard_0.qc.parquet");
        assert_eq!(discover(&vcf, &[b.clone(), a.clone()]).unwrap(), vec![b, a]);
    }

    #[test]
    fn other_vcf_shards_ignored() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = dir.path().join("x.vcf.gz");
        touch(dir.path(), "y.vcf.gz.shard_0.qc.parquet");
        assert!(discover(&vcf, &[]).is_err());
    }
}
