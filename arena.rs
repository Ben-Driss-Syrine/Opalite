//! Arena allocator for efficient memory management of sequence records.
//! 
//! This module provides a memory-efficient storage system for FASTQ records
//! using a single contiguous buffer and index-based references.

use std::mem::{size_of, size_of_val};

/// Reference to a record within the arena.
/// Uses 32-bit offsets to support up to 4GB of sequence data.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct RecordRef {
    id_start: u32,
    id_len: u16,
    seq_start: u32,
    seq_len: u32,  // u32 to support longer sequences
    qual_start: u32,
}

/// Arena-based storage for FASTQ records.
///
/// Stores all records in a single contiguous buffer with an index of RecordRefs.
/// Reduces memory overhead by eliminating per-record allocation overhead.
pub struct RecordArena {
    pub buffer: Vec<u8>,
    pub offsets: Vec<RecordRef>,
}

impl RecordArena {
    /// Merge another arena into this one
    pub fn merge(&mut self, other: &mut RecordArena) {
        let offset = self.buffer.len();
        
        // Update the offsets in the other arena
        for rec in &mut other.offsets {
            rec.id_start += offset as u32;
            rec.seq_start += offset as u32;
            rec.qual_start += offset as u32;
        }
        
        // Append the data and offsets
        self.buffer.append(&mut other.buffer);
        self.offsets.append(&mut other.offsets);
    }
}

impl RecordArena {
    /// Create a new arena with pre-allocated capacity.
    /// 
    /// # Arguments
    /// * `records` - Estimated number of records to store
    /// * `avg_record_size` - Average size of each record in bytes
    pub fn with_capacity(records: usize, avg_record_size: usize) -> Self {
        Self {
            buffer: Vec::with_capacity(records * avg_record_size),
            offsets: Vec::with_capacity(records),
        }
    }

    /// Add a new record to the arena.
    /// 
    /// # Arguments
    /// * `id` - Read identifier (e.g., "@SRR123.1")
    /// * `sequence` - DNA sequence (e.g., "ACGT")
    /// * `quality` - Quality scores (same length as sequence)
    #[inline]
    pub fn add_record(&mut self, id: &[u8], sequence: &[u8], quality: &[u8]) -> RecordRef {
        debug_assert_eq!(sequence.len(), quality.len(), 
                        "Sequence and quality must be the same length");
        
        let rec = RecordRef {
            id_start: self.buffer.len() as u32,
            id_len: id.len() as u16,
            seq_start: (self.buffer.len() + id.len()) as u32,
            seq_len: sequence.len() as u32,
            qual_start: (self.buffer.len() + id.len() + sequence.len()) as u32,
        };

        // Store data in buffer: [id][sequence][quality]
        self.buffer.extend_from_slice(id);
        self.buffer.extend_from_slice(sequence);
        self.buffer.extend_from_slice(quality);
        
        self.offsets.push(rec);
        rec
    }

    /// Get the read ID for a record.
    #[inline]
    pub fn get_id(&self, rec: &RecordRef) -> &[u8] {
        let start = rec.id_start as usize;
        let end = start + rec.id_len as usize;
        &self.buffer[start..end]
    }

    /// Get the sequence for a record.
    #[inline]
    pub fn get_sequence(&self, rec: &RecordRef) -> &[u8] {
        let start = rec.seq_start as usize;
        let end = start + rec.seq_len as usize;
        &self.buffer[start..end]
    }

    /// Get the quality scores for a record.
    #[inline]
    pub fn get_quality(&self, rec: &RecordRef) -> &[u8] {
        let start = rec.qual_start as usize;
        let end = start + rec.seq_len as usize; // Quality length == sequence length
        &self.buffer[start..end]
    }

    /// Get the number of records in the arena.
    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len()
    }

    /// Check if the arena is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.offsets.is_empty()
    }

    /// Calculate the total memory footprint in bytes.
    pub fn memory_footprint(&self) -> usize {
        self.buffer.capacity() + 
        self.offsets.capacity() * size_of::<RecordRef>()
    }

    /// Get all record references.
    pub fn iter(&self) -> impl Iterator<Item = &RecordRef> {
        self.offsets.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_arena_basic() {
        let mut arena = RecordArena::with_capacity(10, 100);
        
        let rec1 = arena.add_record(b"@read1", b"ACGT", b"IIII");
        let rec2 = arena.add_record(b"@read2", b"TGCA", b"JJJJ");
        
        assert_eq!(arena.get_id(&rec1), b"@read1");
        assert_eq!(arena.get_sequence(&rec1), b"ACGT");
        assert_eq!(arena.get_quality(&rec1), b"IIII");
        
        assert_eq!(arena.get_id(&rec2), b"@read2");
        assert_eq!(arena.len(), 2);
        
        // Verify memory efficiency
        let footprint = arena.memory_footprint();
        let data_size = b"@read1ACGTIIII".len() + b"@read2TGCAJJJJ".len();
        let index_size = 2 * std::mem::size_of::<RecordRef>();
        assert!(footprint >= data_size + index_size);
    }
}
