//! SAV format reader module using savvy library via FFI
//!
//! This module provides a Rust wrapper around the savvy C++ library for reading SAV2 files.

use anyhow::{bail, Result};
use std::collections::HashSet;
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int};

use crate::variant_reader::{UnifiedVariant, VariantReader};

// FFI declarations for the C bridge
#[link(name = "sav_bridge")]
extern "C" {
    fn sav_reader_new(file_path: *const c_char) -> *mut SavReaderHandle;
    fn sav_reader_free(handle: *mut SavReaderHandle);
    fn sav_reader_good(handle: *const SavReaderHandle) -> c_int;
    fn sav_reader_error(handle: *const SavReaderHandle) -> *const c_char;

    fn sav_reader_sample_count(handle: *const SavReaderHandle) -> usize;
    fn sav_reader_sample_name(handle: *const SavReaderHandle, idx: usize) -> *const c_char;
    fn sav_reader_header_count(handle: *const SavReaderHandle) -> usize;
    fn sav_reader_header_key(handle: *const SavReaderHandle, idx: usize) -> *const c_char;
    fn sav_reader_header_value(handle: *const SavReaderHandle, idx: usize) -> *const c_char;
    fn sav_reader_subset_samples(
        handle: *mut SavReaderHandle,
        sample_ids: *const *const c_char,
        count: usize,
    ) -> usize;

    fn sav_reader_set_region(
        handle: *mut SavReaderHandle,
        chrom: *const c_char,
        start: u64,
        end: u64,
    ) -> c_int;

    fn sav_reader_read(handle: *mut SavReaderHandle) -> c_int;

    fn sav_variant_chrom(handle: *const SavReaderHandle) -> *const c_char;
    fn sav_variant_pos(handle: *const SavReaderHandle) -> u32;
    fn sav_variant_id(handle: *const SavReaderHandle) -> *const c_char;
    fn sav_variant_ref(handle: *const SavReaderHandle) -> *const c_char;
    fn sav_variant_alt_count(handle: *const SavReaderHandle) -> usize;
    fn sav_variant_alt(handle: *const SavReaderHandle, idx: usize) -> *const c_char;
    fn sav_variant_qual(handle: *const SavReaderHandle) -> f32;

    fn sav_variant_filter_count(handle: *const SavReaderHandle) -> usize;
    fn sav_variant_filter(handle: *const SavReaderHandle, idx: usize) -> *const c_char;

    fn sav_variant_has_format(handle: *const SavReaderHandle, key: *const c_char) -> c_int;
    fn sav_variant_get_gt(
        handle: *const SavReaderHandle,
        gt_data: *mut i8,
        max_size: usize,
    ) -> usize;
    fn sav_variant_get_dp(
        handle: *const SavReaderHandle,
        dp_data: *mut i32,
        max_size: usize,
    ) -> c_int;
    fn sav_variant_get_gq(
        handle: *const SavReaderHandle,
        gq_data: *mut i32,
        max_size: usize,
    ) -> c_int;
    fn sav_variant_get_ad(
        handle: *const SavReaderHandle,
        ad_data: *mut i32,
        max_size: usize,
    ) -> usize;

    fn sav_variant_get_info_int(
        handle: *const SavReaderHandle,
        key: *const c_char,
        value: *mut i32,
    ) -> c_int;
    fn sav_variant_get_info_float(
        handle: *const SavReaderHandle,
        key: *const c_char,
        value: *mut f32,
    ) -> c_int;
}

// Opaque handle type (matches C side)
#[repr(C)]
struct SavReaderHandle {
    _private: [u8; 0],
}

/// SAV file reader
pub struct SavReader {
    handle: *mut SavReaderHandle,
    sample_count: usize,
}

// Safety: SavReader can be sent between threads
unsafe impl Send for SavReader {}

impl SavReader {
    /// Open a SAV file for reading
    pub fn new(file_path: &str) -> Result<Self> {
        let c_path = CString::new(file_path)?;

        let handle = unsafe { sav_reader_new(c_path.as_ptr()) };

        if handle.is_null() {
            bail!("Failed to create SAV reader");
        }

        if unsafe { sav_reader_good(handle) } == 0 {
            let error = unsafe {
                let err_ptr = sav_reader_error(handle);
                if err_ptr.is_null() {
                    "Unknown error".to_string()
                } else {
                    CStr::from_ptr(err_ptr).to_string_lossy().into_owned()
                }
            };
            unsafe { sav_reader_free(handle) };
            bail!("Failed to open SAV file: {}", error);
        }

        let sample_count = unsafe { sav_reader_sample_count(handle) };

        Ok(SavReader {
            handle,
            sample_count,
        })
    }

    /// Get the number of samples in the file
    pub fn sample_count(&self) -> usize {
        self.sample_count
    }

    /// Get sample names
    pub fn samples(&self) -> Vec<String> {
        let mut result = Vec::with_capacity(self.sample_count);
        for i in 0..self.sample_count {
            let name_ptr = unsafe { sav_reader_sample_name(self.handle, i) };
            if !name_ptr.is_null() {
                let name = unsafe { CStr::from_ptr(name_ptr).to_string_lossy().into_owned() };
                result.push(name);
            }
        }
        result
    }

    /// Subset samples by IDs
    /// Returns the list of sample IDs that were found in the file
    pub fn subset_samples(&mut self, sample_ids: &[String]) -> Vec<String> {
        let c_strings: Vec<CString> = sample_ids
            .iter()
            .filter_map(|s| CString::new(s.as_str()).ok())
            .collect();

        let c_ptrs: Vec<*const c_char> = c_strings.iter().map(|s| s.as_ptr()).collect();

        let new_count =
            unsafe { sav_reader_subset_samples(self.handle, c_ptrs.as_ptr(), c_ptrs.len()) };

        self.sample_count = new_count;
        self.samples()
    }

    /// Set region for indexed access
    pub fn set_region(&mut self, chrom: &str, start: u64, end: u64) -> Result<()> {
        let c_chrom = CString::new(chrom)?;

        if unsafe { sav_reader_set_region(self.handle, c_chrom.as_ptr(), start, end) } == 0 {
            bail!("Failed to set region {}:{}-{}", chrom, start, end);
        }

        Ok(())
    }

    /// Read the next variant
    /// Returns None at end of file
    pub fn read(&mut self) -> Option<SavVariant> {
        if unsafe { sav_reader_read(self.handle) } == 0 {
            return None;
        }

        Some(SavVariant {
            handle: self.handle,
            sample_count: self.sample_count,
        })
    }

    /// Check if the reader is in a good state
    pub fn good(&self) -> bool {
        unsafe { sav_reader_good(self.handle) != 0 }
    }
}

impl Drop for SavReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe { sav_reader_free(self.handle) };
        }
    }
}

/// A variant record from a SAV file
/// This is a view into the reader's current variant and is only valid until the next read()
pub struct SavVariant {
    handle: *mut SavReaderHandle,
    sample_count: usize,
}

impl SavVariant {
    /// Get chromosome
    pub fn chrom(&self) -> String {
        let ptr = unsafe { sav_variant_chrom(self.handle) };
        if ptr.is_null() {
            String::new()
        } else {
            unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() }
        }
    }

    /// Get position (1-based)
    pub fn pos(&self) -> u32 {
        unsafe { sav_variant_pos(self.handle) }
    }

    /// Get variant ID
    pub fn id(&self) -> String {
        let ptr = unsafe { sav_variant_id(self.handle) };
        if ptr.is_null() {
            String::new()
        } else {
            unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() }
        }
    }

    /// Get reference allele
    pub fn ref_allele(&self) -> String {
        let ptr = unsafe { sav_variant_ref(self.handle) };
        if ptr.is_null() {
            String::new()
        } else {
            unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() }
        }
    }

    /// Get alternate alleles
    pub fn alt_alleles(&self) -> Vec<String> {
        let count = unsafe { sav_variant_alt_count(self.handle) };
        let mut result = Vec::with_capacity(count);
        for i in 0..count {
            let ptr = unsafe { sav_variant_alt(self.handle, i) };
            if !ptr.is_null() {
                result.push(unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() });
            }
        }
        result
    }

    /// Get quality score
    pub fn qual(&self) -> f32 {
        unsafe { sav_variant_qual(self.handle) }
    }

    /// Get filter strings
    pub fn filters(&self) -> Vec<String> {
        let count = unsafe { sav_variant_filter_count(self.handle) };
        let mut result = Vec::with_capacity(count);
        for i in 0..count {
            let ptr = unsafe { sav_variant_filter(self.handle, i) };
            if !ptr.is_null() {
                result.push(unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() });
            }
        }
        result
    }

    /// Check if a FORMAT field exists
    pub fn has_format(&self, key: &str) -> bool {
        let c_key = match CString::new(key) {
            Ok(s) => s,
            Err(_) => return false,
        };
        unsafe { sav_variant_has_format(self.handle, c_key.as_ptr()) != 0 }
    }

    /// Get genotype data (GT field)
    /// Returns (ploidy, genotype_data) where genotype_data is a flat array of allele indices
    /// Length is sample_count * ploidy
    pub fn get_gt(&self) -> Result<(usize, Vec<i8>)> {
        if !self.has_format("GT") {
            bail!("GT field not found in variant");
        }

        // Allocate enough space (assume max ploidy of 4)
        let max_size = self.sample_count * 4;
        let mut data = vec![0i8; max_size];

        let ploidy = unsafe { sav_variant_get_gt(self.handle, data.as_mut_ptr(), max_size) };

        if ploidy == 0 {
            bail!("Failed to read GT field");
        }

        data.truncate(self.sample_count * ploidy);
        Ok((ploidy, data))
    }

    /// Get depth data (DP field)
    pub fn get_dp(&self) -> Result<Vec<i32>> {
        if !self.has_format("DP") {
            bail!("DP field not found in variant - this field is required for QC");
        }

        let mut data = vec![0i32; self.sample_count];

        if unsafe { sav_variant_get_dp(self.handle, data.as_mut_ptr(), self.sample_count) } == 0 {
            bail!("Failed to read DP field");
        }

        Ok(data)
    }

    /// Get genotype quality data (GQ field)
    pub fn get_gq(&self) -> Result<Vec<i32>> {
        if !self.has_format("GQ") {
            bail!("GQ field not found in variant - this field is required for QC");
        }

        let mut data = vec![0i32; self.sample_count];

        if unsafe { sav_variant_get_gq(self.handle, data.as_mut_ptr(), self.sample_count) } == 0 {
            bail!("Failed to read GQ field");
        }

        Ok(data)
    }

    /// Get allelic depth data (AD field)
    /// Returns (n_alleles, ad_data) where ad_data is a flat array
    /// Length is sample_count * n_alleles
    pub fn get_ad(&self) -> Result<(usize, Vec<i32>)> {
        if !self.has_format("AD") {
            bail!("AD field not found in variant - this field is required for QC");
        }

        // Allocate enough space (ref + max 10 alts)
        let max_alleles = 11;
        let max_size = self.sample_count * max_alleles;
        let mut data = vec![0i32; max_size];

        let n_alleles = unsafe { sav_variant_get_ad(self.handle, data.as_mut_ptr(), max_size) };

        if n_alleles == 0 {
            bail!("Failed to read AD field");
        }

        data.truncate(self.sample_count * n_alleles);
        Ok((n_alleles, data))
    }

    /// Get INFO field as integer
    pub fn get_info_int(&self, key: &str) -> Option<i32> {
        let c_key = CString::new(key).ok()?;
        let mut value = 0i32;
        if unsafe { sav_variant_get_info_int(self.handle, c_key.as_ptr(), &mut value) } != 0 {
            Some(value)
        } else {
            None
        }
    }

    /// Get INFO field as float
    pub fn get_info_float(&self, key: &str) -> Option<f32> {
        let c_key = CString::new(key).ok()?;
        let mut value = 0.0f32;
        if unsafe { sav_variant_get_info_float(self.handle, c_key.as_ptr(), &mut value) } != 0 {
            Some(value)
        } else {
            None
        }
    }

    /// Get sample count
    pub fn sample_count(&self) -> usize {
        self.sample_count
    }
}

// Implement the VariantReader trait for SavReader
impl VariantReader for SavReader {
    fn samples(&self) -> Vec<String> {
        // Call the existing samples() method
        SavReader::samples(self)
    }

    fn sample_count(&self) -> usize {
        self.sample_count
    }

    fn subset_samples(&mut self, sample_ids: &HashSet<String>) -> Result<Vec<String>> {
        let sample_vec: Vec<String> = sample_ids.iter().cloned().collect();
        let matched = SavReader::subset_samples(self, &sample_vec);

        if matched.is_empty() {
            bail!("No samples from the sample list were found in the SAV file");
        }

        Ok(matched)
    }

    fn set_region(&mut self, chrom: &str, start: u64, end: u64) -> Result<()> {
        SavReader::set_region(self, chrom, start, end)
    }

    fn next_variant(&mut self) -> Result<Option<UnifiedVariant>> {
        let variant = match self.read() {
            Some(v) => v,
            None => return Ok(None),
        };

        // Extract variant information
        let chrom = variant.chrom();
        let pos = variant.pos();
        let id = variant.id();
        let ref_allele = variant.ref_allele();
        let alt_alleles = variant.alt_alleles();
        let qual = variant.qual();
        let filters = variant.filters();

        // Get genotype data
        let (ploidy, gt_data) = variant.get_gt()?;
        let dp = variant.get_dp()?;
        let gq = variant.get_gq()?;

        // Try to get AD (optional)
        let ad = variant.get_ad().ok();

        Ok(Some(UnifiedVariant {
            chrom,
            pos,
            id,
            ref_allele,
            alt_alleles,
            qual,
            filters,
            gt: (ploidy, gt_data),
            dp,
            gq,
            ad,
            rnc_empty: None,
            passthrough: None, // SAV format doesn't support pass-through
        }))
    }

    fn supports_regions(&self) -> bool {
        true // SAV files support indexed region queries
    }

    fn supports_vcf_output(&self) -> bool {
        false // SAV input cannot produce VCF output
    }

    fn header_lines(&self) -> Vec<Vec<u8>> {
        // The file's header key/value pairs as `##key=value` lines (no #CHROM line).
        let count = unsafe { sav_reader_header_count(self.handle) };
        let text = |ptr: *const c_char| {
            if ptr.is_null() {
                String::new()
            } else {
                unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() }
            }
        };
        (0..count)
            .map(|i| {
                let key = text(unsafe { sav_reader_header_key(self.handle, i) });
                let value = text(unsafe { sav_reader_header_value(self.handle, i) });
                format!("##{key}={value}").into_bytes()
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> String {
        format!("{}/tests/data/varoco/{name}", env!("CARGO_MANIFEST_DIR"))
    }

    #[test]
    fn header_lines_come_from_the_sav_file() {
        let reader = SavReader::new(&fixture("masked.sav")).unwrap();
        let lines: Vec<String> = reader
            .header_lines()
            .into_iter()
            .map(|l| String::from_utf8(l).unwrap())
            .collect();
        assert!(lines.iter().all(|l| l.starts_with("##")), "{lines:?}");
        assert!(lines.iter().any(|l| l.starts_with("##fileformat=")), "{lines:?}");
        assert!(
            lines.contains(&"##varoco_exportQC=min_dp=10,min_gq=20".to_string()),
            "{lines:?}"
        );

        let unmasked = SavReader::new(&fixture("unmasked.sav")).unwrap();
        assert!(!unmasked.header_lines().is_empty());
        assert!(unmasked
            .header_lines()
            .iter()
            .all(|l| !l.starts_with(b"##varoco_exportQC")));
    }

    #[test]
    fn test_reader_creation_nonexistent() {
        let result = SavReader::new("/nonexistent/path.sav");
        assert!(result.is_err());
    }
}
