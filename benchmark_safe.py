#!/usr/bin/env python3
"""
Safer FASTQ benchmark runner for Windows / Linux.
- Detects whether each external command exists and skips missing ones.
- Supports running Opalite either via `cargo run --release -- <file>` or a compiled binary.
- Prints stdout/stderr for each run and plots timings (skips None entries).
"""

import time
import subprocess
import shutil
import os
import sys

try:
    import matplotlib.pyplot as plt
except Exception as e:
    print("matplotlib not found: please install with `pip install matplotlib`")
    raise

def run_cmd(cmd, env=None):
    """Run command list `cmd`. Return (elapsed_seconds, stdout+stderr) or (None, error_msg) on failure."""
    exe = cmd[0]
    if shutil.which(exe) is None:
        return None, f"Command not found: {exe}"
    start = time.perf_counter()
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
        elapsed = time.perf_counter() - start
        output = result.stdout + result.stderr
        return elapsed, output
    except Exception as e:
        return None, f"Failed to run {exe}: {e}"

def benchmark_opalite(file_path):
    # Prefer an already-built release binary if present (Windows/Linux).
    exe_path = os.path.join("target", "release", "opalite.exe" if os.name == "nt" else "opalite")
    if os.path.isfile(exe_path) and os.access(exe_path, os.X_OK):
        cmd = [exe_path, file_path]
        print(f"Running compiled binary: {exe_path}")
        return run_cmd(cmd)
    # else try cargo run --release -- <file>
    if shutil.which("cargo"):
        cmd = ["cargo", "run", "--release", "--", file_path]
        print("Running via: cargo run --release -- <file>")
        # On Windows, allow cargo to be found in PATH (it usually is if Rust installed)
        return run_cmd(cmd)
    return None, "No cargo and no compiled opalite binary found."

def benchmark_generic(cmd_list, human_name):
    if isinstance(cmd_list, str):
        cmd_list = [cmd_list]
    return run_cmd(cmd_list)

def benchmark_htslib(file_path):
    # Example placeholder - user must provide an htslib-based CLI or wrapper
    return benchmark_generic(["htslib_fastq_bench", file_path], "htslib")

def benchmark_seqan(file_path):
    return benchmark_generic(["seqan_fastq_bench", file_path], "SeqAn")

def benchmark_rustbio(file_path):
    # Assumes a cargo binary named fastq_bench that accepts 'rustbio' arg; adjust as needed
    if shutil.which("cargo"):
        cmd = ["cargo", "run", "--release", "--bin", "fastq_bench", "--", "rustbio", file_path]
        return run_cmd(cmd)
    return None, "cargo not found for rust-bio run."

def benchmark_noodles(file_path):
    if shutil.which("cargo"):
        cmd = ["cargo", "run", "--release", "--bin", "fastq_bench", "--", "noodles", file_path]
        return run_cmd(cmd)
    return None, "cargo not found for noodles run."

def benchmark_dragen(file_path):
    # DRAGEN is commercial / proprietary. Likely not installed. Detect and skip gracefully.
    return benchmark_generic(["dragen_fastq_benchmark", file_path], "DRAGEN")

def pretty_print_result(name, res):
    elapsed, out = res if isinstance(res, tuple) else (None, str(res))
    if elapsed is None:
        print(f"{name}: SKIPPED / ERROR -> {out}")
    else:
        # Trim long output for readability
        short_out = out.strip()
        if len(short_out) > 500:
            short_out = short_out[:500] + "\n...[truncated]"
        print(f"{name} Output:\n{short_out}\n{name} Time: {elapsed:.3f} s\n")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python benchmark_safe.py <fastq-file>")
        sys.exit(1)

    fastq_file = sys.argv[1]
    results = {}

    print("Benchmarking OpaliteParser...")
    res = benchmark_opalite(fastq_file)
    results["Opalite"] = res
    pretty_print_result("OpaliteParser", res)

    print("Benchmarking rust-bio...")
    res = benchmark_rustbio(fastq_file)
    results["rust-bio"] = res
    pretty_print_result("rust-bio", res)

    print("Benchmarking noodles...")
    res = benchmark_noodles(fastq_file)
    results["noodles"] = res
    pretty_print_result("noodles", res)

    print("Benchmarking DRAGEN...")
    res = benchmark_dragen(fastq_file)
    results["DRAGEN"] = res
    pretty_print_result("DRAGEN", res)

    # Summarize & plot only successful results
    labels = []
    times = []
    for name, r in results.items():
        t, _ = r if isinstance(r, tuple) else (None, str(r))
        if t is not None:
            labels.append(name)
            times.append(t)

    if labels:
        import matplotlib.pyplot as plt
        plt.figure(figsize=(8,5))
        plt.bar(labels, times)
        plt.ylabel("Time (seconds)")
        plt.title("FASTQ Parsing Benchmark")
        plt.tight_layout()
        plt.show()
    else:
        print("No successful runs to plot. Install/point to the CLIs you want to benchmark.")
