"""
Problem 87: Genome Indexing Using Hash Maps

Build an index of a genome using k-mers (short subsequences of length k).
A hash map stores each k-mer as a key and a list of starting positions as
the value. This enables fast O(1) lookup of where any k-mer occurs in the
genome -- the same core idea behind tools like BLAST and BWA.
"""

from collections import defaultdict
from typing import Optional


def build_kmer_index(sequence: str, k: int = 5) -> dict[str, list[int]]:
    """Index a DNA sequence by its k-mers.

    Args:
        sequence: DNA string to index.
        k: Length of each k-mer substring.

    Returns:
        Dictionary mapping each k-mer to a sorted list of start positions.
    """
    index: dict[str, list[int]] = defaultdict(list)
    seq = sequence.upper()
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        index[kmer].append(i)
    return dict(index)


def query_kmer(index: dict[str, list[int]], kmer: str) -> list[int]:
    """Look up all positions of a k-mer in the index.

    Args:
        index: Pre-built k-mer index.
        kmer: K-mer to search for.

    Returns:
        List of start positions (0-based), or empty list if not found.
    """
    return index.get(kmer.upper(), [])


def find_shared_kmers(
    seq1: str, seq2: str, k: int = 5
) -> list[tuple[int, int, str]]:
    """Find shared k-mers between two sequences using index lookup.

    Args:
        seq1: First DNA sequence.
        seq2: Second DNA sequence.
        k: K-mer length.

    Returns:
        List of (pos_in_seq1, pos_in_seq2, kmer) tuples.
    """
    index1 = build_kmer_index(seq1, k)
    shared = []
    seq2_upper = seq2.upper()
    for j in range(len(seq2_upper) - k + 1):
        kmer = seq2_upper[j:j + k]
        if kmer in index1:
            for i in index1[kmer]:
                shared.append((i, j, kmer))
    return shared


def count_unique_kmers(sequence: str, k: int = 5) -> int:
    """Count the number of unique k-mers in a sequence.

    Args:
        sequence: DNA string.
        k: K-mer length.

    Returns:
        Number of distinct k-mers.
    """
    kmers: set[str] = set()
    seq = sequence.upper()
    for i in range(len(seq) - k + 1):
        kmers.add(seq[i:i + k])
    return len(kmers)


def most_frequent_kmers(
    sequence: str, k: int = 5, top_n: int = 5
) -> list[tuple[str, int]]:
    """Find the most frequently occurring k-mers.

    Args:
        sequence: DNA string.
        k: K-mer length.
        top_n: Number of top k-mers to return.

    Returns:
        List of (kmer, count) tuples sorted by count descending.
    """
    index = build_kmer_index(sequence, k)
    kmer_counts = [(kmer, len(positions)) for kmer, positions in index.items()]
    kmer_counts.sort(key=lambda x: x[1], reverse=True)
    return kmer_counts[:top_n]


def find_clumps(
    sequence: str, k: int, window_size: int, min_count: int
) -> list[str]:
    """Find k-mers that form clumps (appear >= min_count times in a window).

    A clump is a k-mer that appears at least min_count times within any
    window of the given size -- biologically relevant for finding regulatory
    regions or repeat-rich areas.

    Args:
        sequence: DNA string.
        k: K-mer length.
        window_size: Size of the sliding window.
        min_count: Minimum occurrences within a window.

    Returns:
        List of k-mers that form clumps.
    """
    clump_kmers: set[str] = set()
    seq = sequence.upper()

    for start in range(len(seq) - window_size + 1):
        window = seq[start:start + window_size]
        counts: dict[str, int] = defaultdict(int)
        for i in range(len(window) - k + 1):
            kmer = window[i:i + k]
            counts[kmer] += 1
            if counts[kmer] >= min_count:
                clump_kmers.add(kmer)

    return sorted(clump_kmers)


if __name__ == "__main__":
    # --- Build and query a genome index ---
    genome = "ATGCGATCGATCGATCGAATGCGATCG"
    k = 5

    print("=== Genome K-mer Index ===")
    print(f"Genome: {genome}")
    print(f"K-mer size: {k}")

    index = build_kmer_index(genome, k)
    print(f"Total unique {k}-mers: {len(index)}")
    print(f"\nFirst 8 entries:")
    for i, (kmer, positions) in enumerate(sorted(index.items())):
        if i >= 8:
            break
        print(f"  {kmer} -> positions {positions}")

    # --- Query specific k-mers ---
    print("\n=== K-mer Queries ===")
    for query in ["ATGCG", "GATCG", "ZZZZZ"]:
        positions = query_kmer(index, query)
        print(f"  '{query}' found at: {positions if positions else 'not found'}")

    # --- Most frequent k-mers ---
    print("\n=== Most Frequent K-mers ===")
    top = most_frequent_kmers(genome, k=4, top_n=5)
    for kmer, count in top:
        print(f"  {kmer}: {count} occurrences")

    # --- Shared k-mers between two sequences ---
    print("\n=== Shared K-mers ===")
    seq_a = "ATGCGATCGA"
    seq_b = "CGATCGATGC"
    shared = find_shared_kmers(seq_a, seq_b, k=4)
    print(f"Seq A: {seq_a}")
    print(f"Seq B: {seq_b}")
    print(f"Shared 4-mers (posA, posB, kmer):")
    for pos_a, pos_b, kmer in shared[:10]:
        print(f"  ({pos_a}, {pos_b}, '{kmer}')")

    # --- Clump finding ---
    print("\n=== Clump Finding ===")
    test_seq = "AAATTTAAATTTAAATTTCCCAAATTT"
    clumps = find_clumps(test_seq, k=3, window_size=12, min_count=3)
    print(f"Sequence: {test_seq}")
    print(f"3-mers appearing >=3 times in any 12-bp window: {clumps}")
