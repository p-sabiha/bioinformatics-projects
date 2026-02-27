"""
Problem 9: Split a DNA Sequence into Codons (Triplets)
========================================================
Split a DNA/RNA sequence into groups of three bases (codons).

Concept:
    The genetic code is read in non-overlapping triplets called codons.
    The reading frame depends on where you start:
    - Frame 1: starts at position 0
    - Frame 2: starts at position 1
    - Frame 3: starts at position 2

    If the sequence length is not a multiple of 3, the leftover bases
    at the end form an incomplete codon.

    For double-stranded DNA, there are 6 reading frames total
    (3 forward + 3 reverse complement).
"""


def split_into_codons(sequence: str, frame: int = 0) -> list[str]:
    """Split a sequence into codons starting at the given reading frame.

    Args:
        sequence: A DNA or RNA sequence string.
        frame: Reading frame offset (0, 1, or 2).

    Returns:
        List of codon strings (3 characters each).
        Incomplete trailing bases are included as a shorter string.
    """
    if frame not in (0, 1, 2):
        raise ValueError("Frame must be 0, 1, or 2")

    sequence = sequence.upper()
    codons = []
    for i in range(frame, len(sequence), 3):
        codon = sequence[i:i + 3]
        codons.append(codon)
    return codons


def display_all_frames(sequence: str) -> None:
    """Display a sequence split into codons for all 3 reading frames."""
    sequence = sequence.upper()
    for frame in range(3):
        codons = split_into_codons(sequence, frame)
        # Build a spaced representation
        prefix = " " * frame
        spaced = " ".join(codons)
        print(f"  Frame +{frame + 1}: {prefix}{spaced}")


if __name__ == "__main__":
    sequences = [
        "ATGAAACCCGGGTAA",
        "ATGCGATCGATCGATCG",
    ]

    for seq in sequences:
        print(f"Sequence: {seq}  (length: {len(seq)})")
        print(f"          {''.join(str(i % 10) for i in range(len(seq)))}")
        display_all_frames(seq)
        print()

    # Demonstrate that frame matters for translation
    print("--- Why reading frame matters ---")
    seq = "AATGCCC"
    for frame in range(3):
        codons = split_into_codons(seq, frame)
        print(f"  Frame +{frame + 1}: {' '.join(codons)}")
    print("  Frame +2 starts with ATG (start codon), others do not!")
