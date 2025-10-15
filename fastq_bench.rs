use std::env;
use std::fs::File;
use std::io::{BufReader, Result};
use bio::io::fastq;
use noodles::fastq as noodles_fastq;

fn rustbio_fastq_benchmark(file_path: &str) -> Result<usize> {
    let reader = fastq::Reader::from_file(file_path)?;
    let mut count = 0;
    for _ in reader.records() {
        count += 1;
    }
    Ok(count)
}

fn noodles_fastq_benchmark(file_path: &str) -> Result<usize> {
    let file = File::open(file_path)?;
    let mut reader = noodles_fastq::Reader::new(BufReader::new(file));
    let mut count = 0;
    for result in reader.records() {
        let _ = result?;
        count += 1;
    }
    Ok(count)
}

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: fastq_bench <rustbio|noodles> <file>");
        std::process::exit(1);
    }
    let mode = &args[1];
    let file_path = &args[2];
    let start = std::time::Instant::now();
    let count = match mode.as_str() {
        "rustbio" => rustbio_fastq_benchmark(file_path)?,
        "noodles" => noodles_fastq_benchmark(file_path)?,
        _ => {
            eprintln!("Unknown mode: {}", mode);
            std::process::exit(1);
        }
    };
    let elapsed = start.elapsed().as_secs_f64();
    println!("{} records parsed in {:.2} seconds", count, elapsed);
    Ok(())
}
