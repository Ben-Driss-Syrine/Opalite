import time
import subprocess
import os
import matplotlib.pyplot as plt
import json

# Benchmark Rust OpaliteParser via CLI

def benchmark_opalite(file_path):
    start = time.time()
    result = subprocess.run(["cargo", "run", "--release", "--", file_path], capture_output=True, text=True)
    end = time.time()
    print("OpaliteParser Output:", result.stdout)
    print(f"OpaliteParser Time: {end - start:.2f} seconds")
    return end - start

# Benchmark other libraries (htslib, SeqAn, rust-bio/noodles, DRAGEN)
# These are placeholders; you must install and provide CLI tools or Python bindings for each

def benchmark_htslib(file_path):
    start = time.time()
    # Replace with actual htslib command or Python binding
    result = subprocess.run(["hts_fastq_benchmark", file_path], capture_output=True, text=True)
    end = time.time()
    print("htslib Output:", result.stdout)
    print(f"htslib Time: {end - start:.2f} seconds")
    return end - start

def benchmark_seqan(file_path):
    start = time.time()
    # Replace with actual SeqAn command or Python binding
    result = subprocess.run(["seqan_fastq_benchmark", file_path], capture_output=True, text=True)
    end = time.time()
    print("SeqAn Output:", result.stdout)
    print(f"SeqAn Time: {end - start:.2f} seconds")
    return end - start

def benchmark_rustbio(file_path):
    start = time.time()
    result = subprocess.run(["cargo", "run", "--release", "--bin", "fastq_bench", "rustbio", file_path], capture_output=True, text=True)
    end = time.time()
    print("rust-bio Output:", result.stdout)
    print(f"rust-bio Time: {end - start:.2f} seconds")
    return end - start

def benchmark_noodles(file_path):
    start = time.time()
    result = subprocess.run(["cargo", "run", "--release", "--bin", "fastq_bench", "noodles", file_path], capture_output=True, text=True)
    end = time.time()
    print("noodles Output:", result.stdout)
    print(f"noodles Time: {end - start:.2f} seconds")
    return end - start

def benchmark_dragen(file_path):
    start = time.time()
    # Replace with actual DRAGEN command or Python binding
    result = subprocess.run(["dragen_fastq_benchmark", file_path], capture_output=True, text=True)
    end = time.time()
    print("DRAGEN Output:", result.stdout)
    print(f"DRAGEN Time: {end - start:.2f} seconds")
    return end - start

def run_cmd(cmd):
    start = time.time()
    result = subprocess.run(cmd, capture_output=True, text=True)
    end = time.time()
    print(f"{' '.join(cmd)} Output:\n{result.stdout.strip()[:500]}\n...\nTime: {end - start:.2f} seconds\n")
    return end - start

def benchmark_opalite_kmer(file_path):
    return run_cmd(["cargo", "run", "--release", "--bin", "opalite-index", file_path])

def benchmark_bio_kmer(file_path):
    return run_cmd(["cargo", "run", "--release", "--bin", "bio_kmer", file_path])

def benchmark_noodles_kmer(file_path):
    return run_cmd(["cargo", "run", "--release", "--bin", "noodles_kmer", file_path])

def benchmark_opalite_pipeline(manifest_path, fastq_path):
    result = subprocess.run([
        "cargo", "run", "--release", "--bin", "pipeline",
        "--manifest", manifest_path,
        "--input", fastq_path,
        "--profile", "precision"
    ], capture_output=True, text=True)
    metrics = json.loads(result.stdout)
    return {
        "throughput_gbps": metrics["throughput"],
        "precision_loss": metrics["max_relative_error"],
        "memory_peak_gb": metrics["peak_rss"],
        "checkpoint_overhead_pct": metrics["checkpoint_time_pct"]
    }

if __name__ == "__main__":
    manifest = "example.pipeline"
    fastq_file = "SRR1523230_1.fastq"
    file_size_bytes = os.path.getsize(fastq_file)
    file_size_gb = file_size_bytes / (1024 ** 3)
    print("Benchmarking OpaliteParser...")
    opalite_time = benchmark_opalite(fastq_file)
    print("Benchmarking rust-bio...")
    rustbio_time = benchmark_rustbio(fastq_file)
    print("Benchmarking noodles...")
    noodles_time = benchmark_noodles(fastq_file)
    print("\nSummary:")
    print(f"OpaliteParser: {opalite_time:.2f} s")
    print(f"rust-bio: {rustbio_time:.2f} s")
    print(f"noodles: {noodles_time:.2f} s")

    # Plot results
    labels = ["OpaliteParser", "rust-bio", "noodles"]
    times = [opalite_time, rustbio_time, noodles_time]
    # DRAGEN approximation: 7x rust-bio throughput
    if rustbio_time:
        rustbio_gbps = file_size_gb / rustbio_time
        dragen_gbps = rustbio_gbps * 7
        dragen_time_approx = file_size_gb / dragen_gbps if dragen_gbps else None
        labels.append("DRAGEN (approx)")
        times.append(dragen_time_approx)
    # Filter out None values before plotting
    plot_labels = []
    plot_times = []
    for label, t in zip(labels, times):
        if t is not None:
            plot_labels.append(label)
            plot_times.append(t)
    plt.figure(figsize=(8, 5))
    plt.bar(plot_labels, plot_times, color=["#4e79a7", "#f28e2b", "#e15759", "#76b7b2"][:len(plot_labels)])
    plt.ylabel("Time (seconds)")
    plt.title("FASTQ Parsing Benchmark")
    plt.tight_layout()
    plt.show()

    ref_file = "reference.fastq"
    print("Benchmarking Opalite k-mer index...")
    opalite_kmer_time = benchmark_opalite_kmer(ref_file)
    print("Benchmarking rust-bio k-mer index...")
    bio_kmer_time = benchmark_bio_kmer(ref_file)
    print("Benchmarking noodles k-mer index...")
    noodles_kmer_time = benchmark_noodles_kmer(ref_file)
    print("\nSummary:")
    print(f"Opalite: {opalite_kmer_time:.2f} s")
    print(f"rust-bio: {bio_kmer_time:.2f} s")
    print(f"noodles: {noodles_kmer_time:.2f} s")
    # Plot results
    labels_kmer = ["Opalite", "rust-bio", "noodles"]
    times_kmer = [opalite_kmer_time, bio_kmer_time, noodles_kmer_time]
    plt.figure(figsize=(8, 5))
    plt.bar(labels_kmer, times_kmer, color=["#4e79a7", "#f28e2b", "#e15759"])
    plt.ylabel("Time (seconds)")
    plt.title("K-mer Indexing Benchmark")
    plt.tight_layout()
    plt.show()

    print("Benchmarking Opalite pipeline...")
    metrics = benchmark_opalite_pipeline(manifest, fastq_file)
    print("Pipeline metrics:")
    for k, v in metrics.items():
        print(f"{k}: {v}")
