"""
Problem 102: Calculate K-mer Frequency for k=3, 4, 6

K-mer frequency analysis reveals sequence composition patterns,
species signatures, and potential functional elements. Different
k values capture different biological signals:
  - k=3 (codons): codon usage bias
  - k=4: restriction sites, regulatory motifs
  - k=6: restriction enzyme recognition sequences
"""

from collections import defaultdict
from typing import Optional


def count_kmers(sequence: str, k: int) -> dict[str, int]:
    """Count all k-mers in a DNA sequence.

    Args:
        sequence: DNA string.
        k: K-mer length.

    Returns:
        Dictionary of kmer -> count sorted by count descending.
    """
    counts: dict[str, int] = defaultdict(int)
    seq = sequence.upper()
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        # Skip k-mers with non-ACGT characters
        if all(b in "ACGT" for b in kmer):
            counts[kmer] += 1
    return dict(sorted(counts.items(), key=lambda x: x[1], reverse=True))


def kmer_frequency_table(
    sequence: str, k_values: list[int]
) -> dict[int, dict[str, int]]:
    """Build k-mer frequency tables for multiple k values.

    Args:
        sequence: DNA string.
        k_values: List of k values (e.g., [3, 4, 6]).

    Returns:
        Nested dict: k -> {kmer: count}.
    """
    return {k: count_kmers(sequence, k) for k in k_values}


def kmer_relative_frequency(
    sequence: str, k: int
) -> dict[str, float]:
    """Calculate relative frequency of each k-mer.

    Args:
        sequence: DNA string.
        k: K-mer length.

    Returns:
        Dictionary of kmer -> relative frequency (fraction of total).
    """
    counts = count_kmers(sequence, k)
    total = sum(counts.values())
    if total == 0:
        return {}
    return {kmer: count / total for kmer, count in counts.items()}


def expected_kmer_frequency(
    sequence: str, k: int
) -> dict[str, float]:
    """Calculate expected k-mer frequency based on base composition.

    Expected frequency of ACGT...N = freq(A) * freq(C) * freq(G) * ... * freq(N)

    Args:
        sequence: DNA string.
        k: K-mer length.

    Returns:
        Dictionary of kmer -> expected frequency.
    """
    seq = sequence.upper()
    n = len(seq)
    base_freq = {b: seq.count(b) / n for b in "ACGT"}

    observed = count_kmers(sequence, k)
    expected = {}
    for kmer in observed:
        exp = 1.0
        for base in kmer:
            exp *= base_freq.get(base, 0)
        expected[kmer] = exp
    return expected


def kmer_enrichment(
    sequence: str, k: int, top_n: int = 10
) -> list[tuple[str, float, float, float]]:
    """Find enriched and depleted k-mers (observed vs expected).

    Args:
        sequence: DNA string.
        k: K-mer length.
        top_n: Number of top enriched/depleted to return.

    Returns:
        List of (kmer, observed_freq, expected_freq, ratio) sorted by ratio.
    """
    obs = kmer_relative_frequency(sequence, k)
    exp = expected_kmer_frequency(sequence, k)

    enrichments = []
    for kmer in obs:
        obs_f = obs[kmer]
        exp_f = exp.get(kmer, 0)
        ratio = obs_f / exp_f if exp_f > 0 else 0
        enrichments.append((kmer, obs_f, exp_f, ratio))

    enrichments.sort(key=lambda x: x[3], reverse=True)
    return enrichments


def compare_kmer_profiles(
    seq1: str, seq2: str, k: int
) -> float:
    """Compare k-mer profiles of two sequences using cosine similarity.

    Args:
        seq1: First DNA sequence.
        seq2: Second DNA sequence.
        k: K-mer length.

    Returns:
        Cosine similarity (0.0 to 1.0). Higher = more similar.
    """
    freq1 = kmer_relative_frequency(seq1, k)
    freq2 = kmer_relative_frequency(seq2, k)

    # Get union of all k-mers
    all_kmers = set(freq1.keys()) | set(freq2.keys())

    # Compute dot product and magnitudes
    dot_product = sum(freq1.get(km, 0) * freq2.get(km, 0) for km in all_kmers)
    mag1 = sum(freq1.get(km, 0) ** 2 for km in all_kmers) ** 0.5
    mag2 = sum(freq2.get(km, 0) ** 2 for km in all_kmers) ** 0.5

    if mag1 == 0 or mag2 == 0:
        return 0.0
    return dot_product / (mag1 * mag2)


def find_palindromic_kmers(k: int, sequence: str) -> list[tuple[str, int]]:
    """Find palindromic k-mers (equal to their reverse complement).

    Many restriction enzymes recognize palindromic sequences.

    Args:
        k: K-mer length (must be even for true palindromes).
        sequence: DNA sequence to search.

    Returns:
        List of (palindromic_kmer, count) tuples.
    """
    complement = str.maketrans("ACGT", "TGCA")

    def reverse_complement(s: str) -> str:
        return s.translate(complement)[::-1]

    counts = count_kmers(sequence, k)
    palindromes = []
    for kmer, count in counts.items():
        if kmer == reverse_complement(kmer):
            palindromes.append((kmer, count))

    palindromes.sort(key=lambda x: x[1], reverse=True)
    return palindromes


if __name__ == "__main__":
    # Test sequence
    seq = (
        "ATGCGATCGATCGATCGAATGCGATCGATCGATCG"
        "GCGCATATGCGCATATGCGCATATGCGCATATGCGC"
        "AATTCCGGAATTCCGGAATTCCGGAATTCCGG"
        "ATGAAAGCTTTTGGATATGAAAGCTTTTGGAT"
        "CCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGG"
    )

    print("=== K-mer Frequency Analysis ===")
    print(f"Sequence length: {len(seq)} bp\n")

    # --- K-mer counts for k=3, 4, 6 ---
    for k in [3, 4, 6]:
        counts = count_kmers(seq, k)
        total_kmers = sum(counts.values())
        unique_kmers = len(counts)
        max_possible = 4 ** k

        print(f"--- k={k} ---")
        print(f"  Total {k}-mers: {total_kmers}")
        print(f"  Unique {k}-mers: {unique_kmers} / {max_possible} possible ({unique_kmers/max_possible*100:.1f}%)")
        print(f"  Top 5 most frequent:")
        for kmer, count in list(counts.items())[:5]:
            freq = count / total_kmers
            print(f"    {kmer}: {count} ({freq:.3f})")
        print()

    # --- Enrichment analysis ---
    print("=== K-mer Enrichment (k=4, top 5 enriched and depleted) ===")
    enrichments = kmer_enrichment(seq, k=4)
    print("  Most enriched:")
    for kmer, obs, exp, ratio in enrichments[:5]:
        print(f"    {kmer}: obs={obs:.4f} exp={exp:.4f} ratio={ratio:.2f}")
    print("  Most depleted:")
    for kmer, obs, exp, ratio in enrichments[-5:]:
        print(f"    {kmer}: obs={obs:.4f} exp={exp:.4f} ratio={ratio:.2f}")

    # --- Palindromic k-mers ---
    print("\n=== Palindromic K-mers (k=4 and k=6) ===")
    for k in [4, 6]:
        palindromes = find_palindromic_kmers(k, seq)
        print(f"  k={k}: {len(palindromes)} palindromic {k}-mers found")
        for kmer, count in palindromes[:5]:
            print(f"    {kmer}: {count} occurrences")

    # --- Compare two sequences ---
    print("\n=== K-mer Profile Comparison ===")
    seq_a = "ATGCGATCGATCGATCGATCGATCG" * 4
    seq_b = "ATGCGATCGATCGATCGATCGATCG" * 4  # identical
    seq_c = "TATATATATATATATATATATATATAT" * 4  # very different

    sim_ab = compare_kmer_profiles(seq_a, seq_b, k=4)
    sim_ac = compare_kmer_profiles(seq_a, seq_c, k=4)
    print(f"  Similarity (A vs B, identical): {sim_ab:.4f}")
    print(f"  Similarity (A vs C, different): {sim_ac:.4f}")
