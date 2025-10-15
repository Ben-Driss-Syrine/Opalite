//! Utility functions for Opalite.

use std::time::{Duration, Instant};

/// A simple progress reporter
pub struct Progress {
    start_time: Instant,
    last_report: Instant,
    report_interval: Duration,
    total: usize,
    processed: usize,
}

impl Progress {
    /// Create a new progress reporter
    pub fn new(total: usize) -> Self {
        Self {
            start_time: Instant::now(),
            last_report: Instant::now(),
            report_interval: Duration::from_secs(1),
            total,
            processed: 0,
        }
    }

    /// Update progress and optionally print a report
    pub fn update(&mut self, count: usize) {
        self.processed += count;
        
        if self.last_report.elapsed() >= self.report_interval {
            self.report();
            self.last_report = Instant::now();
        }
    }

    /// Print a progress report
    pub fn report(&self) {
        let elapsed = self.start_time.elapsed().as_secs_f64();
        let rate = self.processed as f64 / elapsed;
        let remaining = if self.processed > 0 {
            let remaining = self.total - self.processed;
            let time_remaining = remaining as f64 / rate;
            format!("{:.1}s", time_remaining)
        } else {
            "unknown".to_string()
        };

        eprintln!(
            "Processed: {}/{} ({:.1}%), {:.1} records/s, ETA: {}",
            self.processed,
            self.total,
            (self.processed as f64 / self.total as f64) * 100.0,
            rate,
            remaining
        );
    }

    /// Finish and print final statistics
    pub fn finish(self) -> Duration {
        let elapsed = self.start_time.elapsed();
        let rate = self.processed as f64 / elapsed.as_secs_f64();
        
        eprintln!(
            "Processed {} records in {:.2?} ({:.1} records/s)",
            self.processed, elapsed, rate
        );
        
        elapsed
    }
}

/// Reverse complement a DNA sequence
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut rc = Vec::with_capacity(seq.len());
    
    for &b in seq.iter().rev() {
        rc.push(match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'a' => b't',
            b't' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            b'N' => b'N',
            b'n' => b'n',
            _ => b'N',
        });
    }
    
    rc
}

/// Calculate the GC content of a sequence
pub fn gc_content(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    
    let gc = seq.iter().filter(|&&b| b == b'G' || b == b'C' || b == b'g' || b == b'c').count();
    gc as f64 / seq.len() as f64
}

/// Calculate the mean quality score
pub fn mean_quality(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    
    let sum: u32 = qual.iter().map(|&q| q as u32).sum();
    sum as f64 / qual.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_reverse_complement() {
        assert_eq!(
            reverse_complement(b"ACGT"),
            b"ACGT".to_vec()
        );
        assert_eq!(
            reverse_complement(b"ACGTN"),
            b"NACGT".to_vec()
        );
    }
    
    #[test]
    fn test_gc_content() {
        assert_eq!(gc_content(b""), 0.0);
        assert_eq!(gc_content(b"ATAT"), 0.0);
        assert_eq!(gc_content(b"GCGC"), 1.0);
        assert_eq!(gc_content(b"ATGC"), 0.5);
        assert_eq!(gc_content(b"atgc"), 0.5);
    }
    
    #[test]
    fn test_mean_quality() {
        assert_eq!(mean_quality(b""), 0.0);
        assert_eq!(mean_quality(b"!!!!"), 33.0);
        assert_eq!(mean_quality(b"ABCD"), 34.5);
    }
}
