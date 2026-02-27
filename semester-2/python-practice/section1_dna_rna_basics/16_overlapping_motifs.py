"""
Problem 16: Find Overlapping Motifs in DNA
=============================================
Given a DNA sequence and a motif, find ALL occurrences including overlapping ones.

Concept:
    Unlike Problem 15 which found non-overlapping matches, here we find
    every position where the motif starts -- even if matches overlap.

    Example: Finding "ATA" in "GATATA"
    - Non-overlapping: position 1 only (then skip past)
    - Overlapping: positions 1 AND 3

    This is important because biological motifs can overlap. For instance,
    tandem repeats like microsatellites (e.g., CACACACA) contain many
    overlapping occurrences of "CA", "ACA", "CAC", etc.
"""


def find_overlapping_motifs(dna: str, motif: str) -> list[int]:
    """Find all positions where motif occurs, including overlapping matches.

    Args:
        dna: A DNA sequence string.
        motif: The motif pattern to search for.

    Returns:
        List of 0-based start positions of each occurrence.
    """
    dna = dna.upper()
    motif = motif.upper()
    positions = []
    start = 0
    while start <= len(dna) - len(motif):
        pos = dna.find(motif, start)
        if pos == -1:
            break
        positions.append(pos)
        start = pos + 1  # Move forward by only 1 (allows overlaps)
    return positions


def highlight_motif(dna: str, motif: str) -> str:
    """Create a visual highlight showing where the motif occurs.

    Returns a string of the same length as dna, with '^' under motif
    positions and '.' elsewhere.
    """
    dna = dna.upper()
    motif = motif.upper()
    highlight = ["."] * len(dna)
    positions = find_overlapping_motifs(dna, motif)
    for pos in positions:
        for i in range(len(motif)):
            if pos + i < len(dna):
                highlight[pos + i] = "^"
    return "".join(highlight)


if __name__ == "__main__":
    # Compare overlapping vs non-overlapping
    test_cases = [
        ("GATATATATATGCAT", "ATAT"),
        ("AAAAAA", "AA"),
        ("ATGATGATG", "ATG"),
        ("ACACACACACAC", "ACAC"),
    ]

    for dna, motif in test_cases:
        overlapping = find_overlapping_motifs(dna, motif)
        # For comparison, also compute non-overlapping
        non_overlapping = []
        start = 0
        while start <= len(dna) - len(motif):
            pos = dna.find(motif.upper(), start)
            if pos == -1:
                break
            non_overlapping.append(pos)
            start = pos + len(motif)

        print(f"Sequence: {dna}")
        print(f"Motif:    '{motif}'")
        print(f"  Overlapping matches:     {len(overlapping)} at positions {overlapping}")
        print(f"  Non-overlapping matches:  {len(non_overlapping)} at positions {non_overlapping}")
        print(f"  Highlight: {dna}")
        print(f"             {highlight_motif(dna, motif)}")
        print()

    # Practical example: finding TATA box-like sequences
    print("--- Practical example: TATA box search ---")
    promoter = "GCGCGCTATAATGCGCGCGCTATATAAATGCGCGC"
    motif = "TATAAT"
    positions = find_overlapping_motifs(promoter, motif)
    print(f"Promoter region: {promoter}")
    print(f"TATA box motif '{motif}' found at: {positions}")
    print(f"Highlight:       {highlight_motif(promoter, motif)}")
