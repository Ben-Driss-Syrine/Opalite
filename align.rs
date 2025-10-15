//! Sequence alignment functionality for Opalite.

use crate::arena::RecordArena;
use crate::kmer::{MinimizerIndex, SeedMatch};
use std::cmp::min;

/// Alignment result for a read
#[derive(Debug, Clone)]
pub struct Alignment {
    pub score: i32,
    pub query_start: usize,
    pub query_end: usize,
    pub target_start: usize,
    pub target_end: usize,
    pub cigar: Vec<Op>,
}

/// CIGAR operation type
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    Match(usize),
    Insert(usize),
    Delete(usize),
    Mismatch(usize),
}

impl Alignment {
    /// Create a new alignment
    pub fn new() -> Self {
        Self {
            score: 0,
            query_start: 0,
            query_end: 0,
            target_start: 0,
            target_end: 0,
            cigar: Vec::new(),
        }
    }
}

/// Aligner for mapping reads to a reference
pub struct Aligner {
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
    pub min_seed_length: usize,
    pub max_gap: usize,
}

impl Default for Aligner {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: -4,
            gap_open_penalty: -4,
            gap_extend_penalty: -2,
            min_seed_length: 17,
            max_gap: 100,
        }
    }
}

impl Aligner {
    /// Align a read to a reference using seed-and-extend
    pub fn align(&self, query: &[u8], index: &MinimizerIndex) -> Option<Alignment> {
        let seeds = index.find_seeds_with_chaining(query, self.max_gap);
        
        // Simple scoring: just return the first good enough seed
        for seed in seeds {
            if seed.length >= self.min_seed_length {
                return Some(self.extend_alignment(query, seed));
            }
        }
        
        None
    }
    
    /// Extend an alignment from a seed
    fn extend_alignment(&self, _query: &[u8], seed: SeedMatch) -> Alignment {
        // Simplified extension - in a real implementation, this would use
        // banded Smith-Waterman or similar
        let mut alignment = Alignment::new();
        alignment.query_start = seed.query_pos;
        alignment.target_start = seed.ref_pos;
        
        // For now, just return the seed as a match
        alignment.query_end = seed.query_pos + seed.length;
        alignment.target_end = seed.ref_pos + seed.length;
        alignment.score = (seed.length as i32) * self.match_score;
        alignment.cigar.push(Op::Match(seed.length));
        
        alignment
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_aligner() {
        let aligner = Aligner::default();
        let reference = b"ACGTACGTACGTACGT";
        let index = MinimizerIndex::build(reference);
        
        // Exact match
        let query = b"ACGT";
        let alignment = aligner.align(query, &index).unwrap();
        assert_eq!(alignment.score, 8); // 4 * match_score(2)
        
        // No match
        let query = b"NNNN";
        assert!(aligner.align(query, &index).is_none());
    }
}
