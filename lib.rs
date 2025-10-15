pub mod parser;
pub mod kmer;

pub use parser::{OpaliteParser, FastqRecord, RecordIterator};
pub use kmer::{MinimizerIndex, SeedMatch};

use memmap2::{Mmap, MmapOptions};
use rayon::prelude::*;
use memchr::memchr;
use std::fs::File;
use std::error::Error;
use std::sync::Arc;

/// The OpaliteParser struct
pub struct OpaliteParser {
    pub threads: usize,
    pub buffer_size: usize,      // Currently unused, kept for API compatibility
    pub quality_threshold: u8,   // Currently unused in fast mode
    pub fast_mode: bool,
}

impl OpaliteParser {
    /// Full mode parser constructor
    pub fn new(buffer_size: usize, threads: usize, quality_threshold: u8) -> Self {
        Self { threads, buffer_size, quality_threshold, fast_mode: false }
    }

    /// Fast mode parser constructor
    pub fn new_fast(threads: usize) -> Self {
        Self { threads, buffer_size: 0, quality_threshold: 0, fast_mode: true }
    }

    /// Iterate over all FASTQ records and call `func(sequence, quality)` for each
    /// Returns total record count (thread-local, no atomics)
    pub fn for_each_record<F>(&self, path: &str, func: F) -> Result<usize, Box<dyn Error>>
    where
        F: Fn(&[u8], &[u8]) -> Result<(), Box<dyn Error>> + Send + Sync,
    {
        let file = File::open(path)?;
        let mmap = unsafe { MmapOptions::new().map(&file)? };
        let bytes: &[u8] = &mmap;
        let threads = self.threads.max(1);
        let len = bytes.len();
        let mut chunk_starts = Vec::with_capacity(threads + 1);
        chunk_starts.push(0);
        // Precompute chunk boundaries, align to record starts (lines beginning with '@')
        for t in 1..threads {
            let mut i = (len * t) / threads;
            // Scan forward to next '@' at line start
            while i < len && bytes[i] != b'@' { i += 1; }
            chunk_starts.push(i);
        }
        chunk_starts.push(len);
        let arc_bytes = Arc::new(bytes);
        let func = &func;
        let counts: Vec<usize> = (0..threads).into_par_iter().map(|tid| {
            let chunk = &arc_bytes[chunk_starts[tid]..chunk_starts[tid + 1]];
            let mut i = 0;
            let mut local_count = 0;
            while i < chunk.len() {
                // Parse 4-line FASTQ record
                let mut lines = [b""; 4];
                for j in 0..4 {
                    if i >= chunk.len() { break; }
                    if let Some(pos) = memchr(b'\n', &chunk[i..]) {
                        lines[j] = &chunk[i..i + pos];
                        i += pos + 1;
                    } else { i = chunk.len(); break; }
                }
                if lines[0].len() > 0 && lines[1].len() > 0 && lines[2].len() > 0 && lines[3].len() > 0 {
                    func(lines[1], lines[3]).expect("callback");
                    local_count += 1;
                }
            }
            local_count
        }).collect();
        Ok(counts.into_iter().sum())
    }
}
