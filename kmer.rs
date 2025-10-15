// ============================================
// kmer.rs - SIMD-accelerated k-mer indexing
// ============================================
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::arch::x86_64::*;

const K: usize = 31;
const W: usize = 15;
const CHUNK_SIZE: usize = 65536;

#[derive(Debug, Clone, Copy)]
pub struct SeedMatch {
    pub query_pos: usize,
    pub ref_pos: usize,
    pub length: usize,
}

pub struct MinimizerIndex {
    minimizers: FxHashMap<u64, Vec<usize>>,
    reference_len: usize,
}

impl MinimizerIndex {
    pub fn build(reference: &[u8]) -> Self {
        let start = std::time::Instant::now();
        let minimizers: FxHashMap<u64, Vec<usize>> = reference
            .par_chunks(CHUNK_SIZE)
            .enumerate()
            .flat_map(|(chunk_id, chunk)| {
                let offset = chunk_id * CHUNK_SIZE;
                extract_minimizers_simd(chunk, offset)
            })
            .fold(
                || FxHashMap::default(),
                |mut acc, (hash, pos)| {
                    acc.entry(hash).or_insert_with(Vec::new).push(pos);
                    acc
                },
            )
            .reduce(
                || FxHashMap::default(),
                |mut a, b| {
                    for (k, mut v) in b {
                        a.entry(k).or_insert_with(Vec::new).append(&mut v);
                    }
                    a
                },
            );
        println!("Index built in {:.4}s", start.elapsed().as_secs_f64());
        Self {
            minimizers,
            reference_len: reference.len() * 4,
        }
    }
    pub fn find_seeds(&self, query: &[u8]) -> Vec<SeedMatch> {
        let query_minimizers = extract_minimizers_simd(query, 0);
        query_minimizers
            .par_iter()
            .flat_map(|(hash, query_pos)| {
                self.minimizers
                    .get(hash)
                    .map(|positions| {
                        positions
                            .iter()
                            .map(|&ref_pos| SeedMatch {
                                query_pos: *query_pos,
                                ref_pos,
                                length: K,
                            })
                            .collect::<Vec<_>>()
                    })
                    .unwrap_or_default()
            })
            .collect()
    }
    pub fn find_seeds_with_chaining(&self, query: &[u8], max_gap: usize) -> Vec<SeedMatch> {
        let mut seeds = self.find_seeds(query);
        seeds.par_sort_unstable_by_key(|s| {
            (s.ref_pos as isize - s.query_pos as isize, s.query_pos)
        });
        let mut chained = Vec::new();
        let mut last_seed: Option<SeedMatch> = None;
        for seed in seeds {
            if let Some(last) = last_seed {
                let gap = seed.query_pos.saturating_sub(last.query_pos + last.length);
                if gap <= max_gap {
                    chained.push(seed);
                }
            } else {
                chained.push(seed);
            }
            last_seed = Some(seed);
        }
        chained
    }
    pub fn stats(&self) {
        println!("=== Index Stats ===");
        println!("Unique minimizers: {}", self.minimizers.len());
        println!(
            "Avg positions per minimizer: {:.2}",
            self.minimizers.values().map(|v| v.len()).sum::<usize>() as f64
                / self.minimizers.len() as f64
        );
        println!("Reference length: {} bp", self.reference_len);
    }
}
fn extract_minimizers_simd(seq: &[u8], offset: usize) -> Vec<(u64, usize)> {
    let mut minimizers = Vec::with_capacity(seq.len() / W);
    if seq.len() < K + W {
        return minimizers;
    }
    for i in 0..=(seq.len().saturating_sub(K + W)) {
        let window = &seq[i..i + K + W];
        let (min_hash, min_pos) = find_minimizer_window(window);
        minimizers.push((min_hash, offset + i + min_pos));
    }
    minimizers
}
#[inline]
fn find_minimizer_window(window: &[u8]) -> (u64, usize) {
    let mut min_hash = u64::MAX;
    let mut min_pos = 0;
    for i in 0..=(window.len().saturating_sub(K)) {
        let kmer = &window[i..i + K];
        let hash = hash_kmer_simd(kmer);
        if hash < min_hash {
            min_hash = hash;
            min_pos = i;
        }
    }
    (min_hash, min_pos)
}
#[inline]
fn hash_kmer_simd(kmer: &[u8]) -> u64 {
    const FNV_PRIME: u64 = 0x100000001b3;
    const FNV_OFFSET: u64 = 0xcbf29ce484222325;
    #[cfg(target_arch = "x86_64")]
    unsafe {
        if is_x86_feature_detected!("avx2") {
            return hash_kmer_avx2(kmer);
        }
    }
    kmer.iter().fold(FNV_OFFSET, |hash, &byte| {
        (hash ^ byte as u64).wrapping_mul(FNV_PRIME)
    })
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn hash_kmer_avx2(kmer: &[u8]) -> u64 {
    const FNV_PRIME: u64 = 0x100000001b3;
    let mut hash = 0xcbf29ce484222325u64;
    let chunks = kmer.chunks_exact(32);
    let remainder = chunks.remainder();
    for chunk in chunks {
        let data = _mm256_loadu_si256(chunk.as_ptr() as *const __m256i);
        let bytes: [u8; 32] = std::mem::transmute(data);
        for &byte in &bytes {
            hash = (hash ^ byte as u64).wrapping_mul(FNV_PRIME);
        }
    }
    for &byte in remainder {
        hash = (hash ^ byte as u64).wrapping_mul(FNV_PRIME);
    }
    hash
}
pub fn generate_random_sequence(length: usize) -> Vec<u8> {
    use rand::Rng;
    let mut rng = rand::thread_rng();
    let mut seq = vec![0u8; (length + 3) / 4];
    if seq.len() > 1024 {
        seq.par_iter_mut().for_each(|byte| {
            *byte = rand::thread_rng().gen();
        });
    } else {
        for byte in &mut seq {
            *byte = rng.gen();
        }
    }
    seq
}
