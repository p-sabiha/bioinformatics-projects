"""
Problem 21: Hamming Distance Between Two Sequences

The Hamming distance between two strings of equal length is the number of
positions at which the corresponding characters differ. In bioinformatics,
this measures the minimum number of point mutations (substitutions) needed
to transform one sequence into the other.

Key concept:
    - Only works on sequences of EQUAL length.
    - Each position is compared independently.
    - A higher Hamming distance means more divergence between sequences.

Example:
    Seq1: AGCTTAGC
    Seq2: AGCTTGGC
              ^        -> 1 mismatch at position 5 (A vs G)
    Hamming distance = 1
"""


def hamming_distance(seq1: str, seq2: str) -> int:
    """
    Calculate the Hamming distance between two sequences of equal length.

    Args:
        seq1: First biological sequence (DNA, RNA, or protein).
        seq2: Second biological sequence of the same length.

    Returns:
        Number of positions where the two sequences differ.

    Raises:
        ValueError: If the sequences have different lengths.
    """
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequences must be of equal length. "
            f"Got {len(seq1)} and {len(seq2)}."
        )

    distance = 0
    for i in range(len(seq1)):
        if seq1[i] != seq2[i]:
            distance += 1

    return distance


def mismatch_positions(seq1: str, seq2: str) -> list[int]:
    """
    Return the 0-based positions where two equal-length sequences differ.

    Args:
        seq1: First sequence.
        seq2: Second sequence of the same length.

    Returns:
        List of positions (0-indexed) where mismatches occur.
    """
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be of equal length.")

    return [i for i in range(len(seq1)) if seq1[i] != seq2[i]]


if __name__ == "__main__":
    # --- Example 1: Simple DNA comparison ---
    dna1 = "AGCTTAGCATCG"
    dna2 = "AGCTTGGCATCA"
    #               ^          ^  -> positions 5 and 11

    dist = hamming_distance(dna1, dna2)
    positions = mismatch_positions(dna1, dna2)

    print("=" * 50)
    print("Hamming Distance Calculator")
    print("=" * 50)
    print(f"Sequence 1: {dna1}")
    print(f"Sequence 2: {dna2}")
    print(f"Hamming distance: {dist}")
    print(f"Mismatch positions (0-indexed): {positions}")

    # Show a visual alignment
    match_line = ""
    for a, b in zip(dna1, dna2):
        match_line += "|" if a == b else "X"
    print(f"\nVisual alignment:")
    print(f"  {dna1}")
    print(f"  {match_line}")
    print(f"  {dna2}")

    # --- Example 2: Protein sequences ---
    print("\n" + "=" * 50)
    prot1 = "MVLSPADKTN"
    prot2 = "MVLSAADKTN"
    #             ^         -> position 4

    dist2 = hamming_distance(prot1, prot2)
    pos2 = mismatch_positions(prot1, prot2)
    print(f"Protein 1:  {prot1}")
    print(f"Protein 2:  {prot2}")
    print(f"Hamming distance: {dist2}")
    print(f"Mismatch positions: {pos2}")

    # --- Example 3: Error case ---
    print("\n" + "=" * 50)
    print("Testing unequal length sequences...")
    try:
        hamming_distance("AGCT", "AGC")
    except ValueError as e:
        print(f"Caught expected error: {e}")
