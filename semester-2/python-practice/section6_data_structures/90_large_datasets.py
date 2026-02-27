"""
Problem 90: Handle Large Datasets Efficiently

Demonstrates generators, chunked reading, and lazy evaluation for
processing large biological datasets without loading everything into memory.
Key techniques: generator functions, itertools, and chunked I/O.
"""

import os
import tempfile
import random
from typing import Iterator, Generator


def generate_random_sequences(
    n: int, length: int = 100
) -> Generator[tuple[str, str], None, None]:
    """Generate n random DNA sequences lazily (one at a time).

    This is a generator -- it yields sequences one by one instead of
    building a list of all n sequences in memory.

    Args:
        n: Number of sequences to generate.
        length: Length of each sequence.

    Yields:
        Tuple of (sequence_id, dna_string).
    """
    bases = "ACGT"
    for i in range(n):
        seq = "".join(random.choice(bases) for _ in range(length))
        yield (f"seq_{i:07d}", seq)


def write_fasta(filepath: str, n_sequences: int, seq_length: int = 100) -> None:
    """Write a FASTA file with random sequences (for demo purposes).

    Args:
        filepath: Output file path.
        n_sequences: Number of sequences to write.
        seq_length: Length of each sequence.
    """
    with open(filepath, "w") as f:
        for seq_id, seq in generate_random_sequences(n_sequences, seq_length):
            f.write(f">{seq_id}\n")
            # Write sequence in lines of 80 characters
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def read_fasta_lazy(filepath: str) -> Generator[tuple[str, str], None, None]:
    """Read a FASTA file lazily, yielding one record at a time.

    This never loads the entire file into memory -- crucial for
    files with millions of sequences.

    Args:
        filepath: Path to the FASTA file.

    Yields:
        Tuple of (header, sequence).
    """
    header = ""
    sequence_parts: list[str] = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    yield (header, "".join(sequence_parts))
                header = line[1:]
                sequence_parts = []
            elif line:
                sequence_parts.append(line)

    if header:
        yield (header, "".join(sequence_parts))


def chunked_reader(
    filepath: str, chunk_size: int = 1000
) -> Generator[list[tuple[str, str]], None, None]:
    """Read a FASTA file in chunks of N records at a time.

    Useful for batch processing: load chunk, process, discard, repeat.

    Args:
        filepath: Path to the FASTA file.
        chunk_size: Number of records per chunk.

    Yields:
        List of (header, sequence) tuples.
    """
    chunk: list[tuple[str, str]] = []
    for record in read_fasta_lazy(filepath):
        chunk.append(record)
        if len(chunk) >= chunk_size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def process_sequences_streaming(
    filepath: str,
) -> dict[str, float]:
    """Process sequences in a streaming fashion -- compute stats without
    loading all sequences into memory.

    Args:
        filepath: Path to FASTA file.

    Returns:
        Dictionary with summary statistics.
    """
    total_seqs = 0
    total_length = 0
    total_gc = 0
    min_len = float("inf")
    max_len = 0

    for header, seq in read_fasta_lazy(filepath):
        seq_len = len(seq)
        gc = sum(1 for b in seq.upper() if b in "GC")

        total_seqs += 1
        total_length += seq_len
        total_gc += gc
        min_len = min(min_len, seq_len)
        max_len = max(max_len, seq_len)

    avg_len = total_length / total_seqs if total_seqs > 0 else 0
    avg_gc = total_gc / total_length if total_length > 0 else 0

    return {
        "total_sequences": total_seqs,
        "total_bases": total_length,
        "avg_length": avg_len,
        "min_length": min_len if min_len != float("inf") else 0,
        "max_length": max_len,
        "avg_gc_content": avg_gc,
    }


def filter_sequences(
    filepath: str,
    min_length: int = 0,
    max_gc: float = 1.0,
    min_gc: float = 0.0,
) -> Generator[tuple[str, str], None, None]:
    """Filter sequences from a FASTA file by length and GC content.

    Args:
        filepath: Path to FASTA file.
        min_length: Minimum sequence length to keep.
        max_gc: Maximum GC fraction.
        min_gc: Minimum GC fraction.

    Yields:
        (header, sequence) tuples that pass all filters.
    """
    for header, seq in read_fasta_lazy(filepath):
        if len(seq) < min_length:
            continue
        gc = sum(1 for b in seq.upper() if b in "GC") / len(seq) if seq else 0
        if min_gc <= gc <= max_gc:
            yield (header, seq)


def count_lines_lazy(filepath: str) -> int:
    """Count lines in a file without loading it all into memory.

    Args:
        filepath: Path to file.

    Returns:
        Number of lines.
    """
    count = 0
    with open(filepath) as f:
        for _ in f:
            count += 1
    return count


if __name__ == "__main__":
    random.seed(42)

    # Create a temporary FASTA file with 5000 sequences
    tmp_dir = tempfile.mkdtemp()
    fasta_path = os.path.join(tmp_dir, "test_sequences.fasta")

    print("=== Writing Test FASTA File ===")
    write_fasta(fasta_path, n_sequences=5000, seq_length=150)
    file_size = os.path.getsize(fasta_path)
    print(f"Created: {fasta_path}")
    print(f"File size: {file_size:,} bytes ({file_size / 1024:.1f} KB)")

    # --- Streaming statistics ---
    print("\n=== Streaming Statistics (no full load) ===")
    stats = process_sequences_streaming(fasta_path)
    for key, val in stats.items():
        if isinstance(val, float):
            print(f"  {key}: {val:.4f}")
        else:
            print(f"  {key}: {val}")

    # --- Chunked reading ---
    print("\n=== Chunked Reading (500 records/chunk) ===")
    chunk_num = 0
    for chunk in chunked_reader(fasta_path, chunk_size=500):
        chunk_num += 1
        avg_gc = sum(
            sum(1 for b in seq.upper() if b in "GC") / len(seq)
            for _, seq in chunk
        ) / len(chunk)
        if chunk_num <= 3:
            print(f"  Chunk {chunk_num}: {len(chunk)} sequences, avg GC={avg_gc:.4f}")
    print(f"  ... total chunks processed: {chunk_num}")

    # --- Filtered reading ---
    print("\n=== Filtered Sequences (GC between 0.55 and 0.65) ===")
    filtered_count = 0
    for header, seq in filter_sequences(fasta_path, min_gc=0.55, max_gc=0.65):
        filtered_count += 1
    print(f"  Sequences passing filter: {filtered_count} / {stats['total_sequences']}")

    # --- Generator pipeline (composable) ---
    print("\n=== Generator Pipeline Demo ===")
    print("  Reading first 5 sequences lazily:")
    for i, (header, seq) in enumerate(read_fasta_lazy(fasta_path)):
        if i >= 5:
            break
        print(f"    {header}: {seq[:30]}... (len={len(seq)})")

    # Clean up
    os.remove(fasta_path)
    os.rmdir(tmp_dir)
    print(f"\nCleaned up temporary files.")
