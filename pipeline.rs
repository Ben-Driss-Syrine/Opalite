//! Pipeline for processing FASTQ files through the Opalite workflow.

use std::path::Path;
use std::fs::File;
use memmap2::Mmap;
use rayon::prelude::*;
use crate::arena::{RecordArena, RecordRef};
use crate::quality::QualityStorage;

/// Parser for FASTQ files with memory-mapped I/O.
pub struct FastqParser {
    chunk_size: usize,
}

impl FastqParser {
    /// Create a new FastqParser with default settings.
    pub fn new() -> Self {
        Self {
            chunk_size: 16 * 1024 * 1024, // 16MB chunks for better memory usage
        }
    }

    /// Parse a FASTQ file into a RecordArena.
    pub fn parse_file(&self, path: &Path) -> std::io::Result<RecordArena> {
        let file = File::open(path)?;
        let mmap = unsafe { Mmap::map(&file)? };
        self.parse_mmap(&mmap)
    }

    /// Parse a memory-mapped FASTQ file.
    pub fn parse_mmap(&self, data: &[u8]) -> std::io::Result<RecordArena> {
        let boundaries = self.find_chunk_boundaries(data);
        let chunks: Vec<RecordArena> = boundaries.par_windows(2)
            .map(|window| {
                let chunk = &data[window[0]..window[1]];
                self.parse_chunk(chunk)
            })
            .collect();

        // Merge all chunks into a single arena
        Ok(self.merge_arenas(chunks))
    }

    fn find_chunk_boundaries(&self, data: &[u8]) -> Vec<usize> {
        let mut boundaries = vec![0];
        let chunk_size = self.chunk_size.min(data.len());
        let mut pos = chunk_size;

        while pos < data.len() {
            // Find the next record start
            while pos < data.len() && data[pos] != b'@' {
                pos += 1;
            }
            if pos < data.len() {
                boundaries.push(pos);
                pos += chunk_size;
            }
        }

        boundaries.push(data.len());
        boundaries
    }

    fn parse_chunk(&self, chunk: &[u8]) -> RecordArena {
        // Estimate records in this chunk (avg FASTQ record ~300 bytes)
        let estimated_records = (chunk.len() / 300).max(100);
        let mut arena = RecordArena::with_capacity(estimated_records, 300);
        let mut pos = 0;

        while pos < chunk.len() {
            // Skip to the next record
            while pos < chunk.len() && chunk[pos] != b'@' {
                pos += 1;
            }
            if pos >= chunk.len() {
                break;
            }

            let id_start = pos;
            
            // Find ID end (first newline)
            let id_end = match chunk[pos..].iter().position(|&b| b == b'\n') {
                Some(p) => pos + p,
                None => break,
            };
            
            // Sequence starts after ID line
            let seq_start = id_end + 1;
            let seq_end = match chunk[seq_start..].iter().position(|&b| b == b'\n') {
                Some(p) => seq_start + p,
                None => break,
            };
            
            // Skip separator line (starts with '+')
            let sep_start = seq_end + 1;
            let qual_start = match chunk[sep_start..].iter().position(|&b| b == b'\n') {
                Some(p) => sep_start + p + 1,
                None => break,
            };
            
            // Quality scores end at the next newline or end of chunk
            let qual_end = match chunk[qual_start..].iter().position(|&b| b == b'\n') {
                Some(p) => qual_start + p,
                None => chunk.len(),
            };
            
            // Extract the record parts
            let id = &chunk[id_start..id_end];
            let seq = &chunk[seq_start..seq_end];
            let qual = &chunk[qual_start..qual_end];
            
            // Add to arena
            arena.add_record(id, seq, qual);
            
            // Move to next record
            pos = qual_end + 1;
        }
        
        arena
    }
    
    fn merge_arenas(&self, arenas: Vec<RecordArena>) -> RecordArena {
        if arenas.is_empty() {
            return RecordArena::with_capacity(0, 0);
        }
        
        // Calculate total capacity
        let total_records: usize = arenas.iter().map(|a| a.len()).sum();
        let total_bytes: usize = arenas.iter().map(|a| a.buffer.len()).sum();
        
        let avg_record_size = if total_records > 0 {
            total_bytes / total_records
        } else {
            0
        };
        
        let mut merged = RecordArena::with_capacity(total_records, avg_record_size);
        
        // Merge all arenas
        for mut arena in arenas {
            merged.merge(&mut arena);
        }
        
        merged
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    
    fn test_fastq() -> PathBuf {
        let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        path.push("test_data/small.fastq");
        path
    }
    
    #[test]
    fn test_parser() {
        let parser = FastqParser::new();
        let result = parser.parse_file(&test_fastq());
        assert!(result.is_ok());
        
        let arena = result.unwrap();
        assert!(!arena.is_empty());
    }
}
