//! Detection of the `##varoco_exportQC` header and threshold checks.

use anyhow::{bail, Result};

const HEADER_PREFIX: &[u8] = b"##varoco_exportQC=";

/// Thresholds a VAROCO masked export was produced with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VarocoQc {
    pub min_dp: i32,
    pub min_gq: i32,
}

/// Looks for a `##varoco_exportQC=min_dp=<D>,min_gq=<G>` line in the header.
///
/// Returns `Ok(None)` when no such line exists and an error when the line is
/// present but cannot be parsed. The two keys may appear in either order.
pub fn detect(header_lines: &[Vec<u8>]) -> Result<Option<VarocoQc>> {
    for line in header_lines {
        if let Some(value) = line.strip_prefix(HEADER_PREFIX) {
            return parse_value(value).map(Some).map_err(|reason| {
                anyhow::anyhow!(
                    "malformed varoco_exportQC header line ({}): {}",
                    reason,
                    String::from_utf8_lossy(line)
                )
            });
        }
    }
    Ok(None)
}

fn parse_value(value: &[u8]) -> std::result::Result<VarocoQc, &'static str> {
    let text = std::str::from_utf8(value).map_err(|_| "not valid UTF-8")?;
    let mut min_dp = None;
    let mut min_gq = None;
    for field in text.split(',') {
        let (key, raw) = field.split_once('=').ok_or("expected key=value pairs")?;
        let parsed: i32 = raw.parse().map_err(|_| "threshold is not an integer")?;
        let slot = match key {
            "min_dp" => &mut min_dp,
            "min_gq" => &mut min_gq,
            _ => return Err("unknown key"),
        };
        if slot.replace(parsed).is_some() {
            return Err("duplicate key");
        }
    }
    match (min_dp, min_gq) {
        (Some(min_dp), Some(min_gq)) => Ok(VarocoQc { min_dp, min_gq }),
        _ => Err("min_dp and min_gq are both required"),
    }
}

/// Rejects run thresholds that are looser than the ones the VCF was masked with.
///
/// Genotypes masked by the export cannot be recovered, so a QC run may only
/// tighten the thresholds, never relax them.
pub fn check_thresholds(varoco: VarocoQc, min_dp: i32, min_gq: i32) -> Result<()> {
    if min_dp < varoco.min_dp {
        bail!(
            "--min-dp {} is below the VAROCO export threshold {}; the masked VCF cannot support a looser filter",
            min_dp,
            varoco.min_dp
        );
    }
    if min_gq < varoco.min_gq {
        bail!(
            "--min-gq {} is below the VAROCO export threshold {}; the masked VCF cannot support a looser filter",
            min_gq,
            varoco.min_gq
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detect_reads_thresholds() {
        let lines = vec![
            b"##fileformat=VCFv4.3".to_vec(),
            b"##varoco_exportQC=min_dp=10,min_gq=20".to_vec(),
        ];
        assert_eq!(detect(&lines).unwrap(), Some(VarocoQc { min_dp: 10, min_gq: 20 }));
    }

    #[test]
    fn detect_absent_is_none() {
        assert_eq!(detect(&[b"##fileformat=VCFv4.3".to_vec()]).unwrap(), None);
    }

    #[test]
    fn detect_malformed_is_error() {
        assert!(detect(&[b"##varoco_exportQC=min_dp=ten,min_gq=20".to_vec()]).is_err());
        assert!(detect(&[b"##varoco_exportQC=min_gq=20".to_vec()]).is_err());
    }

    #[test]
    fn thresholds_lower_than_varoco_are_rejected() {
        let v = VarocoQc { min_dp: 10, min_gq: 20 };
        assert!(check_thresholds(v, 10, 20).is_ok());
        assert!(check_thresholds(v, 15, 30).is_ok());
        let err = check_thresholds(v, 5, 20).unwrap_err().to_string();
        assert!(err.contains("--min-dp") && err.contains("10"));
        assert!(check_thresholds(v, 10, 19).unwrap_err().to_string().contains("--min-gq"));
    }
}
