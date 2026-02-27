"""
Problem 97: Process 1 Million DNA Sequences Efficiently

Demonstrates how to handle a very large number of sequences using
generators, streaming computation, and chunked processing.
No external packages -- pure Python standard library.

Key insight: never load all sequences into memory at once.
"""

import random
import time
from typing import Generator
from collections import defaultdict


def sequence_generator(
    n: int, length: int = 150
) -> Generator[tuple[str, str], None, None]:
    """Generate n random DNA sequences lazily.

    This simulates reading from a huge FASTQ file -- one record at a time.

    Args:
        n: Total number of sequences.
        length: Length of each sequence.

    Yields:
        (read_id, sequence) tuples.
    """
    bases = "ACGT"
    for i in range(n):
        seq = "".join(random.choice(bases) for _ in range(length))
        yield (f"read_{i:08d}", seq)


def compute_gc(seq: str) -> float:
    """Compute GC content of a sequence."""
    if not seq:
        return 0.0
    return sum(1 for b in seq.upper() if b in "GC") / len(seq)


def streaming_gc_distribution(
    sequences: Generator[tuple[str, str], None, None],
    bins: int = 20,
) -> dict[str, int | float]:
    """Compute GC content distribution in a single pass (streaming).

    Never stores all sequences -- just running counts.

    Args:
        sequences: Generator of (id, sequence) tuples.
        bins: Number of histogram bins (0.0 to 1.0).

    Returns:
        Dict with histogram, mean_gc, total_sequences.
    """
    bin_width = 1.0 / bins
    histogram: dict[int, int] = defaultdict(int)
    total_gc = 0.0
    total_seqs = 0

    for read_id, seq in sequences:
        gc = compute_gc(seq)
        bin_idx = min(int(gc / bin_width), bins - 1)
        histogram[bin_idx] += 1
        total_gc += gc
        total_seqs += 1

    mean_gc = total_gc / total_seqs if total_seqs else 0.0

    # Format histogram
    formatted_hist = {}
    for i in range(bins):
        lower = i * bin_width
        upper = lower + bin_width
        formatted_hist[f"{lower:.2f}-{upper:.2f}"] = histogram.get(i, 0)

    return {
        "histogram": formatted_hist,
        "mean_gc": mean_gc,
        "total_sequences": total_seqs,
    }


def streaming_length_stats(
    sequences: Generator[tuple[str, str], None, None],
) -> dict[str, float]:
    """Compute length statistics in a single streaming pass.

    Uses Welford's online algorithm for variance (no need to store values).

    Args:
        sequences: Generator of (id, sequence) tuples.

    Returns:
        Dict with mean_length, min_length, max_length, std_length.
    """
    n = 0
    mean = 0.0
    m2 = 0.0
    min_len = float("inf")
    max_len = 0

    for read_id, seq in sequences:
        length = len(seq)
        n += 1
        delta = length - mean
        mean += delta / n
        delta2 = length - mean
        m2 += delta * delta2
        min_len = min(min_len, length)
        max_len = max(max_len, length)

    variance = m2 / n if n > 1 else 0.0
    return {
        "total_sequences": n,
        "mean_length": mean,
        "min_length": min_len if min_len != float("inf") else 0,
        "max_length": max_len,
        "std_length": variance ** 0.5,
    }


def streaming_base_composition(
    sequences: Generator[tuple[str, str], None, None],
) -> dict[str, int]:
    """Count total bases across all sequences (streaming).

    Args:
        sequences: Generator of (id, sequence) tuples.

    Returns:
        Dict of base -> total count.
    """
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    for read_id, seq in sequences:
        for base in seq.upper():
            if base in counts:
                counts[base] += 1
    return counts


def filter_by_gc(
    sequences: Generator[tuple[str, str], None, None],
    min_gc: float = 0.3,
    max_gc: float = 0.7,
) -> Generator[tuple[str, str], None, None]:
    """Filter sequences by GC content (streaming -- no memory buildup).

    Args:
        sequences: Generator of (id, sequence) tuples.
        min_gc: Minimum GC content.
        max_gc: Maximum GC content.

    Yields:
        Sequences that pass the GC filter.
    """
    for read_id, seq in sequences:
        gc = compute_gc(seq)
        if min_gc <= gc <= max_gc:
            yield (read_id, seq)


def chunked_processing(
    sequences: Generator[tuple[str, str], None, None],
    chunk_size: int = 10000,
) -> Generator[dict, None, None]:
    """Process sequences in chunks, yielding per-chunk stats.

    Args:
        sequences: Generator of (id, sequence) tuples.
        chunk_size: Records per chunk.

    Yields:
        Dict with per-chunk statistics.
    """
    chunk_num = 0
    chunk: list[tuple[str, str]] = []

    for record in sequences:
        chunk.append(record)
        if len(chunk) >= chunk_size:
            chunk_num += 1
            gc_values = [compute_gc(seq) for _, seq in chunk]
            yield {
                "chunk": chunk_num,
                "size": len(chunk),
                "mean_gc": sum(gc_values) / len(gc_values),
                "min_gc": min(gc_values),
                "max_gc": max(gc_values),
            }
            chunk = []

    if chunk:
        chunk_num += 1
        gc_values = [compute_gc(seq) for _, seq in chunk]
        yield {
            "chunk": chunk_num,
            "size": len(chunk),
            "mean_gc": sum(gc_values) / len(gc_values),
            "min_gc": min(gc_values),
            "max_gc": max(gc_values),
        }


if __name__ == "__main__":
    random.seed(42)
    N = 100_000  # Use 100K for demo speed; concept scales to 1M+

    print(f"=== Processing {N:,} DNA Sequences ===\n")

    # --- Streaming GC distribution ---
    print("1. Streaming GC Distribution")
    start = time.time()
    gc_result = streaming_gc_distribution(sequence_generator(N, 150), bins=10)
    elapsed = time.time() - start
    print(f"   Mean GC: {gc_result['mean_gc']:.4f}")
    print(f"   Total sequences: {gc_result['total_sequences']:,}")
    print(f"   Time: {elapsed:.2f}s")
    print("   Histogram:")
    for bin_range, count in gc_result["histogram"].items():
        bar = "#" * (count // (N // 500))
        print(f"     {bin_range}: {count:>6,} {bar}")

    # --- Streaming base composition ---
    print("\n2. Base Composition")
    start = time.time()
    base_counts = streaming_base_composition(sequence_generator(N, 150))
    elapsed = time.time() - start
    total_bases = sum(base_counts.values())
    print(f"   Total bases: {total_bases:,}")
    for base, count in sorted(base_counts.items()):
        if count > 0:
            pct = count / total_bases * 100
            print(f"     {base}: {count:>12,} ({pct:.2f}%)")
    print(f"   Time: {elapsed:.2f}s")

    # --- Streaming filter ---
    print("\n3. Streaming GC Filter (0.45-0.55)")
    start = time.time()
    filtered_count = 0
    for _ in filter_by_gc(sequence_generator(N, 150), 0.45, 0.55):
        filtered_count += 1
    elapsed = time.time() - start
    print(f"   Sequences passing: {filtered_count:,} / {N:,} ({filtered_count/N*100:.1f}%)")
    print(f"   Time: {elapsed:.2f}s")

    # --- Chunked processing ---
    print("\n4. Chunked Processing (10K per chunk)")
    start = time.time()
    chunks_processed = 0
    for chunk_stats in chunked_processing(sequence_generator(N, 150), chunk_size=10000):
        chunks_processed += 1
        if chunks_processed <= 3 or chunks_processed == 10:
            print(f"   Chunk {chunk_stats['chunk']}: "
                  f"size={chunk_stats['size']:,}, "
                  f"mean_gc={chunk_stats['mean_gc']:.4f}")
        elif chunks_processed == 4:
            print("   ...")
    elapsed = time.time() - start
    print(f"   Total chunks: {chunks_processed}")
    print(f"   Time: {elapsed:.2f}s")

    print(f"\nAll processing done with constant memory usage (generator-based).")
