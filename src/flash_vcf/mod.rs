//! The flash reader (TheFlashVcfReaderParallel): high-performance VCF parsing with ISA-L and SIMD.
//!
//! This module provides a fast VCF reader that bypasses rust-htslib's parsing layer:
//! - ISA-L for BGZF decompression (~5-10x faster than zlib)
//! - memchr for SIMD delimiter finding
//! - atoi_simd for SIMD integer parsing
//! - Zero-copy parsing with buffer offsets
//! - Tabix (.tbi) index support for fast region queries
//!
//! Architecture:
//! ```text
//! VCF.gz → BgzfReader (ISA-L, background thread) → line channel → VcfLine (zero-copy)
//!                ↑                                                    → FormatParser (SIMD)
//!        TabixResolver (optional, for region queries)
//! ```
//!
//! With `set_parse_threads(n)`, n > 1, the BGZF thread deals the lines to n parse threads in
//! turn (each with its own `RecordParser`), and the reader takes their records in the same turn,
//! so records keep their file order.

mod bgzf;
mod format;
mod header;
mod parser;
mod reader_parallel;
mod record_parser;
mod tabix_resolver;
#[cfg(test)]
mod test_support;

pub use format::{RNC_HAP1_EMPTY, RNC_HAP2_EMPTY};
pub use reader_parallel::TheFlashVcfReaderParallel;
