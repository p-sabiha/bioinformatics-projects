"""
Problem 95: Parallel Thinking Conceptual

Understand how to split bioinformatics tasks for parallel execution.
Covers the MapReduce concept applied to genomics:
  - Map: apply a function to each chunk independently
  - Reduce: combine results from all chunks

This file demonstrates the concepts using sequential simulation
(standard library only -- no multiprocessing needed to grasp the pattern).
"""

from typing import Callable, Any
from collections import defaultdict


# ---------------------------------------------------------------------------
# MapReduce Framework (conceptual, sequential simulation)
# ---------------------------------------------------------------------------

def map_reduce(
    data: list,
    map_func: Callable[[Any], Any],
    reduce_func: Callable[[list], Any],
    n_chunks: int = 4,
) -> Any:
    """Simulate a MapReduce pipeline.

    1. Split data into chunks (simulating distribution to workers).
    2. Apply map_func to each chunk (the "Map" step).
    3. Apply reduce_func to combine all mapped results (the "Reduce" step).

    Args:
        data: Input data list.
        map_func: Function applied to each chunk.
        reduce_func: Function to combine mapped results.
        n_chunks: Number of chunks to split data into.

    Returns:
        Final reduced result.
    """
    # Split into chunks
    chunks = split_into_chunks(data, n_chunks)
    print(f"  [Split] {len(data)} items -> {len(chunks)} chunks "
          f"(sizes: {[len(c) for c in chunks]})")

    # Map phase
    mapped_results = []
    for i, chunk in enumerate(chunks):
        result = map_func(chunk)
        mapped_results.append(result)
        print(f"  [Map] chunk {i}: {len(chunk)} items -> result computed")

    # Reduce phase
    final = reduce_func(mapped_results)
    print(f"  [Reduce] {len(mapped_results)} partial results -> final result")
    return final


def split_into_chunks(data: list, n: int) -> list[list]:
    """Split a list into n roughly equal chunks.

    Args:
        data: Input list.
        n: Number of chunks.

    Returns:
        List of sublists.
    """
    chunk_size = max(1, len(data) // n)
    chunks = []
    for i in range(0, len(data), chunk_size):
        chunks.append(data[i:i + chunk_size])
    return chunks


# ---------------------------------------------------------------------------
# Example 1: Count nucleotides across a large genome (MapReduce)
# ---------------------------------------------------------------------------

def map_count_bases(chunk: list[str]) -> dict[str, int]:
    """Map: count bases in a chunk of sequences."""
    counts: dict[str, int] = {"A": 0, "C": 0, "G": 0, "T": 0}
    for seq in chunk:
        for base in seq.upper():
            if base in counts:
                counts[base] += 1
    return counts


def reduce_merge_counts(results: list[dict[str, int]]) -> dict[str, int]:
    """Reduce: merge base counts from all chunks."""
    total: dict[str, int] = {"A": 0, "C": 0, "G": 0, "T": 0}
    for partial in results:
        for base, count in partial.items():
            total[base] += count
    return total


# ---------------------------------------------------------------------------
# Example 2: Find GC-rich sequences (filter pattern)
# ---------------------------------------------------------------------------

def map_find_gc_rich(
    chunk: list[tuple[str, str]], threshold: float = 0.6
) -> list[tuple[str, float]]:
    """Map: find sequences with GC > threshold."""
    gc_rich = []
    for seq_id, seq in chunk:
        gc = sum(1 for b in seq.upper() if b in "GC") / len(seq) if seq else 0
        if gc >= threshold:
            gc_rich.append((seq_id, gc))
    return gc_rich


def reduce_collect_gc_rich(results: list[list]) -> list[tuple[str, float]]:
    """Reduce: collect all GC-rich sequences from chunks."""
    combined = []
    for partial in results:
        combined.extend(partial)
    return combined


# ---------------------------------------------------------------------------
# Example 3: K-mer counting across chunks
# ---------------------------------------------------------------------------

def map_count_kmers(args: tuple[list[str], int]) -> dict[str, int]:
    """Map: count k-mers in a chunk of sequences."""
    sequences, k = args
    counts: dict[str, int] = defaultdict(int)
    for seq in sequences:
        seq_upper = seq.upper()
        for i in range(len(seq_upper) - k + 1):
            counts[seq_upper[i:i + k]] += 1
    return dict(counts)


def reduce_merge_kmer_counts(results: list[dict[str, int]]) -> dict[str, int]:
    """Reduce: merge k-mer counts."""
    total: dict[str, int] = defaultdict(int)
    for partial in results:
        for kmer, count in partial.items():
            total[kmer] += count
    return dict(sorted(total.items(), key=lambda x: x[1], reverse=True))


# ---------------------------------------------------------------------------
# Conceptual: How real tools parallelize bioinformatics
# ---------------------------------------------------------------------------

def explain_parallel_strategies() -> str:
    """Describe common parallelization strategies in bioinformatics."""
    return """
    Common Parallelization Strategies in Bioinformatics:
    ====================================================

    1. SPLIT BY CHROMOSOME
       - Each chromosome processed independently
       - Used by: GATK HaplotypeCaller, variant callers
       - Example: Call variants on chr1-chr22+chrX+chrY in parallel

    2. SPLIT BY GENOMIC REGION
       - Divide genome into N equal regions
       - Each worker processes one region
       - Used by: DeepVariant, FreeBayes

    3. SPLIT BY SAMPLE
       - Each sample processed independently
       - Used by: alignment (BWA), QC (FastQC)
       - Embarrassingly parallel -- no communication needed

    4. SPLIT BY READ PAIRS
       - Divide FASTQ into chunks of reads
       - Each chunk aligned independently
       - Results merged afterward
       - Used by: BWA-MEM2, minimap2

    5. PIPELINE PARALLELISM
       - Different stages run simultaneously
       - Stage 1 output feeds Stage 2 input
       - Used by: Nextflow, Snakemake workflows

    6. MAP-REDUCE FOR COUNTING
       - Map: count features in each chunk
       - Reduce: sum all partial counts
       - Used by: RNA-seq quantification, k-mer counting
    """


if __name__ == "__main__":
    import random
    random.seed(42)

    # Generate test data
    bases = "ACGT"
    sequences = [
        "".join(random.choice(bases) for _ in range(100))
        for _ in range(1000)
    ]

    # --- Example 1: Base counting with MapReduce ---
    print("=== Example 1: Nucleotide Counting (MapReduce) ===")
    base_counts = map_reduce(
        data=sequences,
        map_func=map_count_bases,
        reduce_func=reduce_merge_counts,
        n_chunks=4,
    )
    total = sum(base_counts.values())
    print("Result:")
    for base in "ACGT":
        pct = base_counts[base] / total * 100
        print(f"  {base}: {base_counts[base]:,} ({pct:.1f}%)")

    # --- Example 2: Filter GC-rich sequences ---
    print("\n=== Example 2: Find GC-Rich Sequences (MapReduce) ===")
    labeled_seqs = [(f"seq_{i}", seq) for i, seq in enumerate(sequences)]
    gc_rich = map_reduce(
        data=labeled_seqs,
        map_func=lambda chunk: map_find_gc_rich(chunk, threshold=0.6),
        reduce_func=reduce_collect_gc_rich,
        n_chunks=4,
    )
    print(f"Result: {len(gc_rich)} sequences with GC >= 60%")
    for seq_id, gc in gc_rich[:5]:
        print(f"  {seq_id}: GC={gc:.3f}")
    if len(gc_rich) > 5:
        print(f"  ... and {len(gc_rich) - 5} more")

    # --- Example 3: K-mer counting ---
    print("\n=== Example 3: K-mer Counting (MapReduce) ===")
    k = 4
    chunks = split_into_chunks(sequences, 4)
    chunk_args = [(chunk, k) for chunk in chunks]

    # Manual map-reduce (since args differ from simple pattern)
    mapped = [map_count_kmers(args) for args in chunk_args]
    kmer_counts = reduce_merge_kmer_counts(mapped)
    print(f"Unique {k}-mers: {len(kmer_counts)}")
    print("Top 10:")
    for kmer, count in list(kmer_counts.items())[:10]:
        print(f"  {kmer}: {count}")

    # --- Conceptual explanation ---
    print("\n=== Parallel Strategies in Bioinformatics ===")
    print(explain_parallel_strategies())
