"""
Problem 1: Count Nucleotides in a DNA Sequence
================================================
Given a DNA string, count the occurrences of each nucleotide (A, T, G, C).

Concept:
    DNA is made up of four nucleotide bases:
    - Adenine (A)
    - Thymine (T)
    - Guanine (G)
    - Cytosine (C)
    Counting nucleotides is the most fundamental operation in sequence analysis.
"""


def count_nucleotides(dna: str) -> dict[str, int]:
    """Count occurrences of each nucleotide in a DNA sequence.

    Args:
        dna: A string representing a DNA sequence (uppercase).

    Returns:
        A dictionary with counts for A, T, G, C.
    """
    dna = dna.upper()
    counts = {"A": 0, "T": 0, "G": 0, "C": 0}
    for base in dna:
        if base in counts:
            counts[base] += 1
    return counts


if __name__ == "__main__":
    # Sample DNA sequences
    sequences = [
        "ATGCGATCGATCGATCG",
        "AAAAAATTTTTTGGGGGGCCCCCC",
        "ATCG",
    ]

    for seq in sequences:
        result = count_nucleotides(seq)
        print(f"Sequence: {seq}")
        print(f"  A={result['A']}  T={result['T']}  G={result['G']}  C={result['C']}")
        print(f"  Total bases: {sum(result.values())}")
        print()
