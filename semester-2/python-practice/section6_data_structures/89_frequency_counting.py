"""
Problem 89: Frequency Counting Optimization

Efficient frequency counting in bioinformatics contexts:
- Nucleotide frequencies
- K-mer counting
- Amino acid composition
- Codon usage bias

Demonstrates Counter-like approaches using standard library collections.Counter
and manual dictionary-based counting for performance comparison.
"""

from collections import Counter, defaultdict
from typing import Optional


def nucleotide_frequency(sequence: str) -> dict[str, int]:
    """Count each nucleotide in a DNA sequence using Counter.

    Args:
        sequence: DNA string.

    Returns:
        Dictionary of base -> count.
    """
    return dict(Counter(sequence.upper()))


def nucleotide_frequency_manual(sequence: str) -> dict[str, int]:
    """Count nucleotides using a manual dictionary approach.

    This is the same result as Counter but shows the underlying logic.

    Args:
        sequence: DNA string.

    Returns:
        Dictionary of base -> count for A, C, G, T.
    """
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    for base in sequence.upper():
        if base in counts:
            counts[base] += 1
    return counts


def kmer_frequency(sequence: str, k: int) -> dict[str, int]:
    """Count all k-mer occurrences in a sequence.

    Args:
        sequence: DNA string.
        k: K-mer length.

    Returns:
        Dictionary of kmer -> count, sorted by count descending.
    """
    counts: dict[str, int] = defaultdict(int)
    seq = sequence.upper()
    for i in range(len(seq) - k + 1):
        counts[seq[i:i + k]] += 1
    # Return sorted by frequency
    return dict(sorted(counts.items(), key=lambda x: x[1], reverse=True))


def amino_acid_composition(protein: str) -> dict[str, float]:
    """Calculate amino acid composition as percentages.

    Args:
        protein: Protein sequence (single-letter codes).

    Returns:
        Dictionary of amino acid -> percentage.
    """
    counts = Counter(protein.upper())
    total = sum(counts.values())
    if total == 0:
        return {}
    return {aa: (count / total) * 100 for aa, count in sorted(counts.items())}


def codon_usage(coding_sequence: str) -> dict[str, dict[str, float]]:
    """Calculate codon usage bias grouped by amino acid.

    For each amino acid, shows how often each synonym codon is used
    relative to other codons encoding the same amino acid.

    Args:
        coding_sequence: DNA string (length should be multiple of 3).

    Returns:
        Nested dict: amino_acid -> {codon: relative_frequency}.
    """
    # Minimal codon table for grouping
    codon_to_aa = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "TAT": "Y", "TAC": "Y",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "TGT": "C", "TGC": "C", "TGG": "W",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }

    # Count codons
    codon_counts: dict[str, int] = defaultdict(int)
    seq = coding_sequence.upper()
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        if codon in codon_to_aa:
            codon_counts[codon] += 1

    # Group by amino acid
    aa_codons: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for codon, count in codon_counts.items():
        aa = codon_to_aa[codon]
        aa_codons[aa][codon] = count

    # Compute relative frequencies
    result: dict[str, dict[str, float]] = {}
    for aa in sorted(aa_codons):
        total = sum(aa_codons[aa].values())
        result[aa] = {
            codon: count / total
            for codon, count in sorted(aa_codons[aa].items())
        }
    return result


def dinucleotide_frequency(sequence: str) -> dict[str, float]:
    """Calculate observed/expected dinucleotide frequency ratios.

    The ratio of observed to expected frequency can reveal selection
    pressures (e.g., CpG suppression in vertebrate genomes).

    Args:
        sequence: DNA string.

    Returns:
        Dictionary of dinucleotide -> observed/expected ratio.
    """
    seq = sequence.upper()
    n = len(seq)

    # Single nucleotide frequencies
    mono = Counter(seq)
    # Dinucleotide counts
    di: dict[str, int] = defaultdict(int)
    for i in range(n - 1):
        di[seq[i:i + 2]] += 1

    ratios = {}
    for dinuc, obs_count in sorted(di.items()):
        expected = (mono[dinuc[0]] / n) * (mono[dinuc[1]] / n) * (n - 1)
        if expected > 0:
            ratios[dinuc] = obs_count / expected
    return ratios


def top_n_elements(counts: dict[str, int], n: int = 10) -> list[tuple[str, int]]:
    """Get top N most frequent elements efficiently.

    Args:
        counts: Dictionary of element -> count.
        n: Number of top elements.

    Returns:
        List of (element, count) tuples.
    """
    return sorted(counts.items(), key=lambda x: x[1], reverse=True)[:n]


if __name__ == "__main__":
    # --- Nucleotide frequency ---
    dna = "ATGCGATCGATCGATCGAATGCGATCGATCGATCG"
    print("=== Nucleotide Frequency ===")
    print(f"Sequence: {dna}")
    freq = nucleotide_frequency(dna)
    for base in "ACGT":
        print(f"  {base}: {freq.get(base, 0)}")

    # --- K-mer frequency ---
    print("\n=== K-mer Frequency (k=3) ===")
    trimers = kmer_frequency(dna, k=3)
    top5 = top_n_elements(trimers, 5)
    for kmer, count in top5:
        print(f"  {kmer}: {count}")

    # --- Amino acid composition ---
    print("\n=== Amino Acid Composition ===")
    protein = "MAKTFGLVDNASRRMAKTFGRLVDNAKK"
    print(f"Protein: {protein}")
    aa_comp = amino_acid_composition(protein)
    for aa, pct in aa_comp.items():
        print(f"  {aa}: {pct:.1f}%")

    # --- Codon usage ---
    print("\n=== Codon Usage Bias ===")
    cds = "ATGGCTGCAGCTGCCGCAGCTGCGGCTGCAGCA"
    print(f"CDS: {cds}")
    usage = codon_usage(cds)
    for aa, codons in usage.items():
        codon_str = ", ".join(f"{c}={f:.2f}" for c, f in codons.items())
        print(f"  {aa}: {codon_str}")

    # --- Dinucleotide ratios ---
    print("\n=== Dinucleotide Observed/Expected Ratios ===")
    test_seq = "ATGCGATCGATCGATCGAATGCGATCG" * 10
    ratios = dinucleotide_frequency(test_seq)
    for dinuc, ratio in ratios.items():
        flag = " <-- suppressed" if ratio < 0.5 else (" <-- enriched" if ratio > 1.5 else "")
        print(f"  {dinuc}: {ratio:.3f}{flag}")
