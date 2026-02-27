"""
Problem 65: Handle Large Files Efficiently

Biological Context:
    Genomics data files are often enormous:
      - A single human whole-genome FASTQ: 50-200 GB
      - A BAM alignment file: 30-100 GB
      - A VCF file for population studies: 10+ GB
      - Reference genome FASTA: 3+ GB

    Loading such files entirely into memory is impossible on most systems.
    Instead, bioinformatics workflows rely on:
      - Line-by-line streaming (generators)
      - Chunked reading
      - Memory-mapped files
      - Indexed random access (e.g., .fai, .tbi indexes)

    This script demonstrates memory-efficient file processing techniques
    using Python generators and iterators.

Task:
    Demonstrate line-by-line reading, generator-based FASTQ parsing,
    chunked processing, and memory usage comparison.
"""

import os
import sys
import tempfile
from typing import Iterator


def line_by_line_reader(filepath: str) -> Iterator[str]:
    """
    Generator that yields one line at a time from a file.

    Memory usage: O(1) — only one line in memory at a time.
    """
    with open(filepath, "r") as f:
        for line in f:
            yield line.rstrip("\n")


def fastq_record_generator(filepath: str) -> Iterator[dict[str, str]]:
    """
    Generator that yields one FASTQ record at a time.

    Instead of reading the entire file, this yields one record (4 lines)
    at a time, keeping memory usage constant regardless of file size.

    Yields:
        Dict with 'id', 'sequence', 'quality' keys.
    """
    with open(filepath, "r") as f:
        while True:
            header = f.readline().rstrip("\n")
            if not header:
                break  # end of file

            sequence = f.readline().rstrip("\n")
            separator = f.readline().rstrip("\n")  # '+' line
            quality = f.readline().rstrip("\n")

            if not header.startswith("@"):
                continue

            yield {
                "id": header[1:],
                "sequence": sequence,
                "quality": quality,
            }


def chunked_reader(filepath: str, chunk_size: int = 4096) -> Iterator[str]:
    """
    Read a file in fixed-size byte chunks.

    Useful for binary files or when you want explicit control over I/O.

    Args:
        filepath: Path to the file.
        chunk_size: Bytes per chunk.

    Yields:
        String chunks from the file.
    """
    with open(filepath, "r") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            yield chunk


def count_bases_streaming(filepath: str) -> dict[str, int]:
    """
    Count nucleotide bases in a FASTQ file using streaming.

    Never loads more than one record into memory.

    Returns:
        Dict mapping base -> count.
    """
    counts: dict[str, int] = {"A": 0, "T": 0, "C": 0, "G": 0, "N": 0, "other": 0}

    for record in fastq_record_generator(filepath):
        for base in record["sequence"]:
            base = base.upper()
            if base in counts:
                counts[base] += 1
            else:
                counts["other"] += 1

    return counts


def process_in_batches(
    filepath: str, batch_size: int = 100
) -> Iterator[list[dict[str, str]]]:
    """
    Yield batches of FASTQ records.

    Useful when you want to process N records at a time (e.g., for
    parallel processing or database inserts).

    Args:
        filepath: Path to FASTQ file.
        batch_size: Number of records per batch.

    Yields:
        List of record dicts.
    """
    batch: list[dict[str, str]] = []

    for record in fastq_record_generator(filepath):
        batch.append(record)
        if len(batch) >= batch_size:
            yield batch
            batch = []

    if batch:  # yield any remaining records
        yield batch


def generate_sample_fastq(filepath: str, n_reads: int = 1000) -> None:
    """Generate a sample FASTQ file with n_reads records."""
    import random
    random.seed(42)

    bases = "ATCG"
    with open(filepath, "w") as f:
        for i in range(n_reads):
            read_len = random.randint(50, 150)
            seq = "".join(random.choice(bases) for _ in range(read_len))
            qual = "".join(
                chr(random.randint(33, 73)) for _ in range(read_len)
            )
            f.write(f"@read_{i+1} simulated_read length={read_len}\n")
            f.write(f"{seq}\n")
            f.write("+\n")
            f.write(f"{qual}\n")


if __name__ == "__main__":
    print("=" * 60)
    print("Large File Handling Demo")
    print("=" * 60)

    # Create a sample FASTQ file
    tmp_dir = tempfile.mkdtemp()
    fastq_path = os.path.join(tmp_dir, "sample.fastq")

    n_reads = 5000
    print(f"\nGenerating sample FASTQ with {n_reads:,} reads...")
    generate_sample_fastq(fastq_path, n_reads=n_reads)

    file_size = os.path.getsize(fastq_path)
    print(f"File size: {file_size:,} bytes ({file_size/1024:.1f} KB)")

    # --- Demo 1: Line-by-line reader ---
    print("\n--- Demo 1: Line-by-line reader ---")
    line_count = 0
    for line in line_by_line_reader(fastq_path):
        line_count += 1
    print(f"  Total lines: {line_count:,}")
    print(f"  Expected (4 per read): {n_reads * 4:,}")

    # --- Demo 2: Streaming FASTQ parser ---
    print("\n--- Demo 2: Streaming FASTQ parser ---")
    read_count = 0
    total_bases = 0
    total_length = 0

    for record in fastq_record_generator(fastq_path):
        read_count += 1
        total_bases += len(record["sequence"])
        total_length += len(record["sequence"])

    print(f"  Reads processed: {read_count:,}")
    print(f"  Total bases: {total_bases:,}")
    print(f"  Mean read length: {total_length / read_count:.1f} bp")

    # --- Demo 3: Streaming base counter ---
    print("\n--- Demo 3: Streaming base counter ---")
    base_counts = count_bases_streaming(fastq_path)
    for base, count in sorted(base_counts.items()):
        pct = (count / total_bases * 100) if total_bases else 0
        print(f"  {base}: {count:>10,} ({pct:.1f}%)")

    gc_content = (base_counts["G"] + base_counts["C"]) / total_bases * 100
    print(f"  GC content: {gc_content:.1f}%")

    # --- Demo 4: Batch processing ---
    print("\n--- Demo 4: Batch processing (100 reads per batch) ---")
    batch_num = 0
    for batch in process_in_batches(fastq_path, batch_size=100):
        batch_num += 1
    print(f"  Total batches: {batch_num}")
    print(f"  Expected: {n_reads // 100 + (1 if n_reads % 100 else 0)}")

    # --- Demo 5: Chunked reading ---
    print("\n--- Demo 5: Chunked reading (4 KB chunks) ---")
    chunk_count = 0
    total_bytes = 0
    for chunk in chunked_reader(fastq_path, chunk_size=4096):
        chunk_count += 1
        total_bytes += len(chunk)
    print(f"  Chunks read: {chunk_count}")
    print(f"  Total bytes: {total_bytes:,}")

    # --- Memory comparison ---
    print("\n--- Memory Comparison (conceptual) ---")
    print(f"  Full file in memory:   ~{file_size:>10,} bytes")
    print(f"  One line at a time:    ~{200:>10,} bytes (approx)")
    print(f"  One record at a time:  ~{800:>10,} bytes (approx)")
    print(f"  For a 50 GB FASTQ:")
    print(f"    Full load: 50 GB RAM needed (will crash)")
    print(f"    Streaming: ~1 KB RAM (constant, runs on any machine)")

    # Clean up
    os.remove(fastq_path)
    os.rmdir(tmp_dir)
    print("\nTemporary files cleaned up.")
