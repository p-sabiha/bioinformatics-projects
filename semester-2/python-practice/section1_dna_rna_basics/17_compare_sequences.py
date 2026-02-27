"""
Problem 17: Compare Two Sequences and Count Mismatches
=========================================================
Given two DNA sequences of equal length, count the number of positions
where the bases differ (Hamming distance).

Concept:
    The Hamming distance is the number of positions at which two strings
    of equal length differ. In bioinformatics, this is used to:
    - Measure similarity between sequences
    - Estimate mutation rates
    - Find SNPs (Single Nucleotide Polymorphisms)
    - Evaluate sequencing errors

    A lower Hamming distance means the sequences are more similar.
    Hamming distance of 0 means the sequences are identical.
"""


def hamming_distance(seq1: str, seq2: str) -> int:
    """Calculate the Hamming distance between two sequences.

    Args:
        seq1: First sequence.
        seq2: Second sequence (must be same length as seq1).

    Returns:
        Number of positions where the sequences differ.

    Raises:
        ValueError: If sequences have different lengths.
    """
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequences must be the same length: {len(seq1)} vs {len(seq2)}"
        )
    seq1 = seq1.upper()
    seq2 = seq2.upper()
    return sum(a != b for a, b in zip(seq1, seq2))


def compare_sequences(seq1: str, seq2: str) -> list[dict]:
    """Compare two sequences and return details about each mismatch.

    Args:
        seq1: First sequence.
        seq2: Second sequence (must be same length as seq1).

    Returns:
        List of dicts with 'position', 'base1', 'base2' for each mismatch.
    """
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be the same length")
    seq1 = seq1.upper()
    seq2 = seq2.upper()
    mismatches = []
    for i, (a, b) in enumerate(zip(seq1, seq2)):
        if a != b:
            mismatches.append({"position": i, "base1": a, "base2": b})
    return mismatches


if __name__ == "__main__":
    pairs = [
        ("GAGCCTACTAACGGGAT", "CATCGTAATGACGGCCT", "Rosalind example"),
        ("ATGCGATCGA", "ATGCGATCGA", "Identical sequences"),
        ("AAAAAAAAAA", "TTTTTTTTTT", "Completely different"),
        ("ATGCATGCAT", "ATGAATGAAT", "Few mutations"),
    ]

    for seq1, seq2, label in pairs:
        dist = hamming_distance(seq1, seq2)
        mismatches = compare_sequences(seq1, seq2)

        print(f"--- {label} ---")
        print(f"  Seq 1: {seq1}")
        print(f"  Seq 2: {seq2}")

        # Visual diff line
        diff_line = "".join("|" if a == b else "X" for a, b in zip(seq1.upper(), seq2.upper()))
        print(f"  Match: {diff_line}")
        print(f"  Hamming Distance: {dist} / {len(seq1)} positions")
        print(f"  Similarity: {((len(seq1) - dist) / len(seq1)) * 100:.1f}%")

        if mismatches:
            print(f"  Mismatches:")
            for m in mismatches:
                print(f"    Position {m['position']}: {m['base1']} -> {m['base2']}")
        print()
