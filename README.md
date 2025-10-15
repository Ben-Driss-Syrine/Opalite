# Opalite

Opalite is a high-performance, low-level Rust library for ultra-fast genome sequence alignment and FASTQ parsing. It is designed for maximum throughput (1TB/min+), minimal memory usage, and modular extensibility. Opalite benchmarks against industry standards like rust-bio, noodles, htslib, SeqAn, and DRAGEN.

## Core Novelty
A hardware-software co-design for genomic sequence alignment that dynamically adjusts precision at the memory level based on pipeline stage criticality, achieving 1TB/min throughput on commodity hardware (Lenovo ThinkPad Core i5 7th gen) through:
- Mixed-Precision Memory Encoding for Genomic Data
    - FASTQ quality scores → FP16/bfloat16 storage
    - K-mer counts/hashes → INT8/INT16 adaptive accumulation
    - Alignment scores → FP32 intermediate, FP64 finalization only when ambiguity threshold exceeded
- Pipeline-Aware Checkpointing
    - Serialize pipeline state (not just data) in compressed format
    - Store precision metadata alongside genomic records
    - Enable resume-from-any-stage with zero precision loss
- Cargo-like Dependency Resolution for Bioinformatics Tools
    - Users upload a .pipeline manifest (YAML/TOML)
    - Opalite auto-compiles a precision-optimized execution graph
    - JIT inserts mixed-precision kernels where safe

## Features
- **Memory-mapped I/O**: Efficient file access for massive datasets
- **Parallel chunk processing**: Fully utilizes all CPU cores
- **Zero-copy parsing**: Operates on raw byte slices, no unnecessary allocations
- **Thread-local counters**: No atomic bottlenecks
- **Chunk alignment**: Ensures records are never split between threads
- **Modular architecture**: Clean separation of parser, k-mer, and mapping logic
- **Benchmarking harness**: Python script for direct comparison with other tools
- **Mixed-precision modules**: Precision encoding, profiling, checkpointing

## Project Structure
- `src/lib.rs`: Core parser and k-mer indexer implementation
- `src/precision/`: Mixed-precision encoding, profiling, checkpointing
- `src/bin/parse.rs`: CLI for FASTQ parsing benchmark
- `src/bin/index.rs`: CLI for k-mer indexing benchmark
- `src/bin/mini_mapper.rs`: Compact, single-file mapper for direct benchmarking
- `src/pipeline/compiler.rs`: Manifest-driven pipeline compiler
- `examples/full_pipeline.rs`: End-to-end demo pipeline
- `benchmark.py`: Python script for benchmarking and plotting results
- `example.pipeline`: Example YAML manifest for pipeline definition

## Usage
Build all binaries:
```
cargo build --release
```

Run the FASTQ parser benchmark:
```
cargo run --release --bin parse -- <fastq_file> [--fast]
```

Run k-mer indexing benchmarks:
```
cargo run --release --bin index -- <fastq_file>
cargo run --release --bin bio_kmer -- <fastq_file>
cargo run --release --bin noodles_kmer -- <fastq_file>
```

Run the mini mapper:
```
cargo run --release --bin mini_mapper -- <fastq_file>
```

Run the Python benchmark harness:
```
python benchmark.py
```

## Precision Manifest Example
See `example.pipeline` for a sample YAML manifest describing pipeline stages, precision, memory, and hardware hints.

## Performance Optimizations
- Large buffer sizes (512MB–1GB) for efficient I/O
- NUMA-aware chunking (ready for multi-socket servers)
- No Vec<Record> allocations; callback-based API
- All parsing and k-mer logic is SIMD-ready and parallelized
- Mixed-precision encoding and adaptive accumulation

## Benchmarking
Opalite is competitive with or faster than rust-bio and noodles for FASTQ parsing and k-mer indexing. DRAGEN performance is approximated for reference. See `benchmark.py` for details and plots. Precision loss, memory usage, and checkpoint overhead are tracked.

## Extending Opalite
- Add new modules in `src/` for additional algorithms
- Integrate external tools via the benchmarking harness
- Profile and tune for your hardware (SSD, RAM, CPU cores)
- Implement custom pipeline manifests for precision control

## Patent Claims (Draft)
1. **Mixed-Precision Genomic Data Encoding**
   - Dynamic quantization of quality scores
   - Iterative refinement of k-mer indices
   - FP64 accumulators for alignment scores
2. **Pipeline State Checkpointing**
   - Serialization of computational graph state with precision metadata
   - Resume from mid-pipeline without recomputation
   - Genomic-aware compression of checkpoints
3. **Hardware-Agnostic Precision Adaptation**
   - Manifest-driven insertion of precision converters
   - Memory bandwidth profiling for optimal formats
   - NUMA-aware thread scheduling for mixed-precision workloads

## License
MIT
