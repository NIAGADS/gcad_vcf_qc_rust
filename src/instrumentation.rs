//! Instrumentation module for timing and profiling major program sections.
//!
//! This module provides a simple interface for collecting timing statistics
//! across different phases of VCF processing:
//! - File reading / decompression
//! - QC stats computation
//! - Mendelian error checking
//! - VCF output / compression
//! - TSV output
//!
//! Usage:
//! ```ignore
//! let mut timing = Timing::new();
//!
//! // Time a section
//! timing.start(Phase::VcfReading);
//! // ... do work ...
//! timing.stop(Phase::VcfReading);
//!
//! // Or use the scoped timer
//! {
//!     let _timer = timing.scoped(Phase::QcCompute);
//!     // ... do work ...
//! } // automatically stops when dropped
//!
//! // Print summary
//! timing.print_summary();
//! ```

use std::collections::HashMap;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Processing phases that can be timed
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Phase {
    /// Reading and decompressing VCF/BCF input
    VcfReading,
    /// Restoring masked genotypes from the companion qc.parquet files (masked varoco exports),
    /// including waiting for the companion stream
    CompanionRestore,
    /// Freeing each record's sample arrays after it has been processed
    RecordFree,
    /// Computing QC statistics for each variant
    QcCompute,
    /// Checking Mendelian inheritance errors
    MendelianCheck,
    /// Writing VCF output (including compression)
    VcfWriting,
    /// Writing TSV summary output
    TsvWriting,
    /// Sample summary writing
    SampleSummary,
    /// Total processing time
    Total,
    /// Initialization (loading pedigree, sample lists, etc.)
    Initialization,
}

impl Phase {
    /// Get a human-readable name for the phase
    pub fn name(&self) -> &'static str {
        match self {
            Phase::VcfReading => "VCF Reading",
            Phase::CompanionRestore => "Companion Restore",
            Phase::RecordFree => "Record Free",
            Phase::QcCompute => "QC Computation",
            Phase::MendelianCheck => "Mendelian Errors",
            Phase::VcfWriting => "VCF Writing",
            Phase::TsvWriting => "TSV Writing",
            Phase::SampleSummary => "Sample Summary",
            Phase::Total => "Total",
            Phase::Initialization => "Initialization",
        }
    }
}

/// Statistics for a single phase
#[derive(Debug, Clone, Default)]
pub struct PhaseStats {
    /// Total accumulated duration
    pub total_duration: Duration,
    /// Number of times this phase was entered
    pub call_count: u64,
    /// Currently running start time (if active)
    active_start: Option<Instant>,
}

impl PhaseStats {
    /// Start timing this phase
    fn start(&mut self) {
        self.active_start = Some(Instant::now());
    }

    /// Stop timing this phase and accumulate duration
    fn stop(&mut self) {
        if let Some(start) = self.active_start.take() {
            self.total_duration += start.elapsed();
            self.call_count += 1;
        }
    }

    /// Add duration directly (for bulk updates)
    fn add(&mut self, duration: Duration) {
        self.total_duration += duration;
        self.call_count += 1;
    }

    /// Check if currently active
    fn is_active(&self) -> bool {
        self.active_start.is_some()
    }
}

/// Timing collector for tracking durations across processing phases.
///
/// Thread-safe and can be shared across multiple threads.
#[derive(Debug, Clone)]
pub struct Timing {
    stats: Arc<Mutex<HashMap<Phase, PhaseStats>>>,
    overall_start: Instant,
}

impl Default for Timing {
    fn default() -> Self {
        Self::new()
    }
}

impl Timing {
    /// Create a new timing collector
    pub fn new() -> Self {
        Self {
            stats: Arc::new(Mutex::new(HashMap::new())),
            overall_start: Instant::now(),
        }
    }

    /// Start timing a phase
    pub fn start(&self, phase: Phase) {
        if let Ok(mut stats) = self.stats.lock() {
            stats.entry(phase).or_default().start();
        }
    }

    /// Stop timing a phase
    pub fn stop(&self, phase: Phase) {
        if let Ok(mut stats) = self.stats.lock() {
            if let Some(phase_stats) = stats.get_mut(&phase) {
                phase_stats.stop();
            }
        }
    }

    /// Add a duration directly to a phase (useful for batch updates)
    pub fn add(&self, phase: Phase, duration: Duration) {
        if let Ok(mut stats) = self.stats.lock() {
            stats.entry(phase).or_default().add(duration);
        }
    }

    /// Create a scoped timer that automatically stops when dropped
    pub fn scoped(&self, phase: Phase) -> ScopedTimer {
        self.start(phase);
        ScopedTimer {
            timing: self.clone(),
            phase,
        }
    }

    /// Get the total elapsed time since creation
    pub fn total_elapsed(&self) -> Duration {
        self.overall_start.elapsed()
    }

    /// Get statistics for a specific phase
    pub fn get_phase_stats(&self, phase: Phase) -> Option<PhaseStats> {
        self.stats.lock().ok()?.get(&phase).cloned()
    }

    /// Print a formatted summary of all timing statistics
    pub fn print_summary(&self) {
        let total_elapsed = self.total_elapsed();

        log::info!("Instrumentation Summary:");
        log::info!("────────────────────────────────────────────────────────────────");

        if let Ok(stats) = self.stats.lock() {
            // Define the order of phases to display
            let phase_order = [
                Phase::Initialization,
                Phase::VcfReading,
                Phase::CompanionRestore,
                Phase::QcCompute,
                Phase::MendelianCheck,
                Phase::VcfWriting,
                Phase::TsvWriting,
                Phase::SampleSummary,
                Phase::RecordFree,
            ];

            let mut accounted_time = Duration::ZERO;

            for phase in phase_order.iter() {
                if let Some(phase_stats) = stats.get(phase) {
                    let duration = phase_stats.total_duration;
                    accounted_time += duration;
                    let percent = if total_elapsed.as_secs_f64() > 0.0 {
                        (duration.as_secs_f64() / total_elapsed.as_secs_f64()) * 100.0
                    } else {
                        0.0
                    };

                    log::info!(
                        "  {:<20} {:>10.3}s  ({:>5.1}%)  [{} calls]",
                        phase.name(),
                        duration.as_secs_f64(),
                        percent,
                        phase_stats.call_count
                    );
                }
            }

            // Show unaccounted time (overhead, etc.)
            let unaccounted = total_elapsed.saturating_sub(accounted_time);
            if unaccounted.as_millis() > 0 {
                let percent = (unaccounted.as_secs_f64() / total_elapsed.as_secs_f64()) * 100.0;
                log::info!(
                    "  {:<20} {:>10.3}s  ({:>5.1}%)",
                    "Overhead/Other",
                    unaccounted.as_secs_f64(),
                    percent
                );
            }
        }

        log::info!("────────────────────────────────────────────────────────────────");
        log::info!("  {:<20} {:>10.3}s", "Total Wall Time", total_elapsed.as_secs_f64());
        log::info!("────────────────────────────────────────────────────────────────");
    }

    /// Get a summary as a formatted string (useful for tests)
    pub fn summary_string(&self) -> String {
        let total_elapsed = self.total_elapsed();
        let mut output = String::new();

        if let Ok(stats) = self.stats.lock() {
            let phase_order = [
                Phase::Initialization,
                Phase::VcfReading,
                Phase::CompanionRestore,
                Phase::QcCompute,
                Phase::MendelianCheck,
                Phase::VcfWriting,
                Phase::TsvWriting,
                Phase::SampleSummary,
                Phase::RecordFree,
            ];

            for phase in phase_order.iter() {
                if let Some(phase_stats) = stats.get(phase) {
                    let duration = phase_stats.total_duration;
                    let percent = if total_elapsed.as_secs_f64() > 0.0 {
                        (duration.as_secs_f64() / total_elapsed.as_secs_f64()) * 100.0
                    } else {
                        0.0
                    };

                    output.push_str(&format!(
                        "{}: {:.3}s ({:.1}%)\n",
                        phase.name(),
                        duration.as_secs_f64(),
                        percent
                    ));
                }
            }

            output.push_str(&format!("Total: {:.3}s\n", total_elapsed.as_secs_f64()));
        }

        output
    }
}

/// Scoped timer that automatically stops when dropped.
/// Created via `Timing::scoped()`.
pub struct ScopedTimer {
    timing: Timing,
    phase: Phase,
}

impl Drop for ScopedTimer {
    fn drop(&mut self) {
        self.timing.stop(self.phase);
    }
}

/// Simple stopwatch for timing individual operations.
/// Not thread-safe, but very lightweight.
pub struct Stopwatch {
    start: Instant,
}

impl Stopwatch {
    /// Create and start a new stopwatch
    pub fn start() -> Self {
        Self {
            start: Instant::now(),
        }
    }

    /// Get elapsed time since creation
    pub fn elapsed(&self) -> Duration {
        self.start.elapsed()
    }

    /// Reset the stopwatch and return elapsed time
    pub fn lap(&mut self) -> Duration {
        let elapsed = self.start.elapsed();
        self.start = Instant::now();
        elapsed
    }
}

/// Accumulator for timing statistics during processing.
/// Designed for efficient per-variant timing with minimal overhead.
///
/// Instead of locking on every variant, accumulates locally and
/// flushes to the main Timing periodically.
pub struct TimingAccumulator {
    qc_time: Duration,
    mendelian_time: Duration,
    vcf_write_time: Duration,
    tsv_write_time: Duration,
    vcf_read_time: Duration,
    restore_time: Duration,
    free_time: Duration,
    /// Number of variants processed since last flush
    variant_count: u64,
    /// Flush interval
    flush_interval: u64,
    /// Reference to main timing collector
    timing: Timing,
}

impl TimingAccumulator {
    /// Create a new accumulator that flushes to the given timing collector
    pub fn new(timing: Timing) -> Self {
        Self {
            qc_time: Duration::ZERO,
            mendelian_time: Duration::ZERO,
            vcf_write_time: Duration::ZERO,
            tsv_write_time: Duration::ZERO,
            vcf_read_time: Duration::ZERO,
            restore_time: Duration::ZERO,
            free_time: Duration::ZERO,
            variant_count: 0,
            flush_interval: 10000, // Flush every 10k variants
            timing,
        }
    }

    /// Add QC computation time for a variant
    pub fn add_qc(&mut self, duration: Duration) {
        self.qc_time += duration;
    }

    /// Add Mendelian check time
    pub fn add_mendelian(&mut self, duration: Duration) {
        self.mendelian_time += duration;
    }

    /// Add VCF write time
    pub fn add_vcf_write(&mut self, duration: Duration) {
        self.vcf_write_time += duration;
    }

    /// Add TSV write time
    pub fn add_tsv_write(&mut self, duration: Duration) {
        self.tsv_write_time += duration;
    }

    /// Add VCF read time
    pub fn add_vcf_read(&mut self, duration: Duration) {
        self.vcf_read_time += duration;
    }

    /// Add companion restore time
    pub fn add_restore(&mut self, duration: Duration) {
        self.restore_time += duration;
    }

    /// Add the time spent freeing a record
    pub fn add_free(&mut self, duration: Duration) {
        self.free_time += duration;
    }

    /// Increment variant count and potentially flush
    pub fn tick(&mut self) {
        self.variant_count += 1;
        if self.variant_count >= self.flush_interval {
            self.flush();
        }
    }

    /// Flush accumulated times to the main timing collector
    pub fn flush(&mut self) {
        if self.qc_time > Duration::ZERO {
            self.timing.add(Phase::QcCompute, self.qc_time);
            self.qc_time = Duration::ZERO;
        }
        if self.mendelian_time > Duration::ZERO {
            self.timing.add(Phase::MendelianCheck, self.mendelian_time);
            self.mendelian_time = Duration::ZERO;
        }
        if self.vcf_write_time > Duration::ZERO {
            self.timing.add(Phase::VcfWriting, self.vcf_write_time);
            self.vcf_write_time = Duration::ZERO;
        }
        if self.tsv_write_time > Duration::ZERO {
            self.timing.add(Phase::TsvWriting, self.tsv_write_time);
            self.tsv_write_time = Duration::ZERO;
        }
        if self.vcf_read_time > Duration::ZERO {
            self.timing.add(Phase::VcfReading, self.vcf_read_time);
            self.vcf_read_time = Duration::ZERO;
        }
        if self.restore_time > Duration::ZERO {
            self.timing.add(Phase::CompanionRestore, self.restore_time);
            self.restore_time = Duration::ZERO;
        }
        if self.free_time > Duration::ZERO {
            self.timing.add(Phase::RecordFree, self.free_time);
            self.free_time = Duration::ZERO;
        }
        self.variant_count = 0;
    }
}

impl Drop for TimingAccumulator {
    fn drop(&mut self) {
        // Flush any remaining accumulated time
        self.flush();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::thread;
    use std::time::Duration;

    #[test]
    fn test_timing_basic() {
        let timing = Timing::new();

        timing.start(Phase::QcCompute);
        thread::sleep(Duration::from_millis(10));
        timing.stop(Phase::QcCompute);

        let stats = timing.get_phase_stats(Phase::QcCompute).unwrap();
        assert!(stats.total_duration >= Duration::from_millis(10));
        assert_eq!(stats.call_count, 1);
    }

    #[test]
    fn test_timing_scoped() {
        let timing = Timing::new();

        {
            let _timer = timing.scoped(Phase::VcfReading);
            thread::sleep(Duration::from_millis(10));
        }

        let stats = timing.get_phase_stats(Phase::VcfReading).unwrap();
        assert!(stats.total_duration >= Duration::from_millis(10));
    }

    #[test]
    fn test_timing_add_direct() {
        let timing = Timing::new();

        timing.add(Phase::TsvWriting, Duration::from_millis(100));
        timing.add(Phase::TsvWriting, Duration::from_millis(50));

        let stats = timing.get_phase_stats(Phase::TsvWriting).unwrap();
        assert_eq!(stats.total_duration, Duration::from_millis(150));
        assert_eq!(stats.call_count, 2);
    }

    #[test]
    fn test_stopwatch() {
        let mut sw = Stopwatch::start();
        thread::sleep(Duration::from_millis(10));

        let lap1 = sw.lap();
        assert!(lap1 >= Duration::from_millis(10));

        thread::sleep(Duration::from_millis(5));
        let lap2 = sw.lap();
        assert!(lap2 >= Duration::from_millis(5));
        assert!(lap2 < Duration::from_millis(15)); // Should be reset after first lap
    }

    #[test]
    fn test_accumulator_flush() {
        let timing = Timing::new();
        let mut acc = TimingAccumulator::new(timing.clone());

        acc.add_qc(Duration::from_millis(10));
        acc.add_mendelian(Duration::from_millis(5));
        acc.flush();

        let qc_stats = timing.get_phase_stats(Phase::QcCompute).unwrap();
        assert_eq!(qc_stats.total_duration, Duration::from_millis(10));

        let mend_stats = timing.get_phase_stats(Phase::MendelianCheck).unwrap();
        assert_eq!(mend_stats.total_duration, Duration::from_millis(5));
    }
}
