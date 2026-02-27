"""
Problem 8: Find Start and Stop Codons in a DNA Sequence
=========================================================
Locate all positions of start codons (ATG) and stop codons (TAA, TAG, TGA).

Concept:
    - Start codon: ATG (codes for Methionine, signals translation start)
    - Stop codons: TAA, TAG, TGA (signal translation termination)

    Knowing where start and stop codons are is the first step to finding
    genes (open reading frames) in a DNA sequence.

    Positions are reported as 0-based indices.
"""


def find_codons(dna: str, codon: str) -> list[int]:
    """Find all positions of a specific codon in a DNA sequence.

    Searches for the codon at ANY position (not just in-frame).

    Args:
        dna: A DNA sequence string.
        codon: The 3-letter codon to search for (e.g., "ATG").

    Returns:
        List of 0-based positions where the codon starts.
    """
    dna = dna.upper()
    codon = codon.upper()
    positions = []
    start = 0
    while True:
        pos = dna.find(codon, start)
        if pos == -1:
            break
        positions.append(pos)
        start = pos + 1  # Move forward by 1 to catch overlapping matches
    return positions


def find_start_codons(dna: str) -> list[int]:
    """Find all ATG (start codon) positions."""
    return find_codons(dna, "ATG")


def find_stop_codons(dna: str) -> list[int]:
    """Find all stop codon positions (TAA, TAG, TGA).

    Returns:
        List of (position, codon) tuples, sorted by position.
    """
    dna = dna.upper()
    stops = []
    for codon in ["TAA", "TAG", "TGA"]:
        for pos in find_codons(dna, codon):
            stops.append((pos, codon))
    stops.sort(key=lambda x: x[0])
    return stops


if __name__ == "__main__":
    sequences = [
        "ATGAAACCCGGGTAATAG",
        "ATGCCCATGGGGTGAAAA",
        "TAAATGATGTAGTGATAA",
    ]

    for seq in sequences:
        starts = find_start_codons(seq)
        stops = find_stop_codons(seq)

        print(f"Sequence: {seq}")
        print(f"  Length:  {len(seq)} bp")
        print(f"  Start codons (ATG) at positions: {starts}")
        print(f"  Stop codons:")
        for pos, codon in stops:
            print(f"    {codon} at position {pos}")

        # Visual map
        marker = list("." * len(seq))
        for pos in starts:
            for i in range(3):
                if pos + i < len(seq):
                    marker[pos + i] = "^"
        for pos, _ in stops:
            for i in range(3):
                if pos + i < len(seq):
                    marker[pos + i] = "v"
        print(f"  Markers: {''.join(marker)}")
        print(f"           ^ = start, v = stop")
        print()
