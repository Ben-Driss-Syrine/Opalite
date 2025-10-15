//! SIMD-accelerated sequence operations.

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

/// Compute the Hamming distance between two sequences using SIMD.
/// Returns None if the sequences have different lengths.
pub fn hamming_distance(a: &[u8], b: &[u8]) -> Option<usize> {
    if a.len() != b.len() {
        return None;
    }

    let len = a.len();
    let mut distance = 0;
    
    // Process in chunks of 32 bytes with AVX2
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") && len >= 32 {
            return unsafe { hamming_distance_avx2(a, b) };
        }
    }
    
    // Fallback to scalar implementation
    for i in 0..len {
        if a[i] != b[i] {
            distance += 1;
        }
    }
    
    Some(distance)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn hamming_distance_avx2(a: &[u8], b: &[u8]) -> Option<usize> {
    use std::mem;
    
    let len = a.len();
    let chunk_size = 32;
    let chunks = len / chunk_size;
    let _remainder = len % chunk_size;
    
    let mut distance = 0;
    
    // Process 32-byte chunks
    for i in 0..chunks {
        let a_chunk = a.get_unchecked(i * chunk_size..(i + 1) * chunk_size);
        let b_chunk = b.get_unchecked(i * chunk_size..(i + 1) * chunk_size);
        
        let a_vec = _mm256_loadu_si256(a_chunk.as_ptr() as *const __m256i);
        let b_vec = _mm256_loadu_si256(b_chunk.as_ptr() as *const __m256i);
        
        // Compare bytes (0xFF if different, 0x00 if same)
        let cmp = _mm256_cmpeq_epi8(a_vec, b_vec);
        
        // Count non-matching bytes
        let mask = _mm256_movemask_epi8(cmp);
        distance += (!mask).count_ones() as usize;
    }
    
    // Process remaining bytes
    for i in (chunks * chunk_size)..len {
        if a[i] != b[i] {
            distance += 1;
        }
    }
    
    Some(distance)
}

/// Check if a sequence contains any Ns using SIMD.
pub fn contains_n(seq: &[u8]) -> bool {
    const N_UPPER: u8 = b'N';
    const N_LOWER: u8 = b'n';
    
    // Process in chunks of 32 bytes with AVX2
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") && seq.len() >= 32 {
            return unsafe { contains_n_avx2(seq, N_UPPER, N_LOWER) };
        }
    }
    
    // Fallback to scalar implementation
    seq.iter().any(|&b| b == N_UPPER || b == N_LOWER)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn contains_n_avx2(seq: &[u8], n_upper: u8, n_lower: u8) -> bool {
    let len = seq.len();
    let chunk_size = 32;
    let chunks = len / chunk_size;
    
    let n_upper_vec = _mm256_set1_epi8(n_upper as i8);
    let n_lower_vec = _mm256_set1_epi8(n_lower as i8);
    
    // Process chunks
    for i in 0..chunks {
        let chunk = seq.get_unchecked(i * chunk_size..(i + 1) * chunk_size);
        let vec = _mm256_loadu_si256(chunk.as_ptr() as *const __m256i);
        
        // Check for 'N' or 'n'
        let cmp_upper = _mm256_cmpeq_epi8(vec, n_upper_vec);
        let cmp_lower = _mm256_cmpeq_epi8(vec, n_lower_vec);
        let mask = _mm256_or_si256(cmp_upper, cmp_lower);
        
        if _mm256_movemask_epi8(mask) != 0 {
            return true;
        }
    }
    
    // Check remaining bytes
    for i in (chunks * chunk_size)..len {
        let b = *seq.get_unchecked(i);
        if b == n_upper || b == n_lower {
            return true;
        }
    }
    
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_hamming_distance() {
        let a = b"ACGTACGT";
        let b = b"ACGTACGT";
        assert_eq!(hamming_distance(a, b), Some(0));
        
        let a = b"ACGTACGT";
        let b = b"ACGTACGA";
        assert_eq!(hamming_distance(a, b), Some(1));
        
        let a = b"ACGT";
        let b = b"ACGTACGT";
        assert_eq!(hamming_distance(a, b), None);
    }
    
    #[test]
    fn test_contains_n() {
        assert!(!contains_n(b"ACGT"));
        assert!(contains_n(b"ACNT"));
        assert!(contains_n(b"acnt"));
        assert!(!contains_n(b""));
    }
}
