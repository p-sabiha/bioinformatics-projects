"""
Problem 15: Find Motif Occurrences in DNA
============================================
Given a DNA sequence and a motif (short pattern), find all non-overlapping
occurrences of the motif.

Concept:
    A motif is a short, recurring pattern in DNA that has biological
    significance. Examples include:
    - Transcription factor binding sites
    - Promoter elements (e.g., TATA box = TATAAA)
    - Restriction enzyme recognition sites
    - Splice site signals

    This problem finds exact matches. Real motif search often uses
    position weight matrices (PWMs) or regular expressions for
    degenerate motifs.
"""


def find_motif(dna: str, motif: str) -> list[int]:
    """Find all non-overlapping positions of a motif in a DNA sequence.

    Args:
        dna: A DNA sequence string.
        motif: The motif pattern to search for.

    Returns:
        List of 0-based start positions of each non-overlapping match.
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
        start = pos + len(motif)  # Non-overlapping: jump past the match
    return positions


def find_motif_with_context(dna: str, motif: str, context: int = 5) -> list[dict]:
    """Find motif occurrences and return surrounding context.

    Args:
        dna: A DNA sequence string.
        motif: The motif pattern to search for.
        context: Number of flanking bases to include on each side.

    Returns:
        List of dicts with 'position', 'left_flank', 'match', 'right_flank'.
    """
    dna = dna.upper()
    motif = motif.upper()
    results = []
    positions = find_motif(dna, motif)

    for pos in positions:
        left_start = max(0, pos - context)
        right_end = min(len(dna), pos + len(motif) + context)
        results.append({
            "position": pos,
            "left_flank": dna[left_start:pos],
            "match": dna[pos:pos + len(motif)],
            "right_flank": dna[pos + len(motif):right_end],
        })
    return results


if __name__ == "__main__":
    dna = "GATATATGCATATACTTATAATGCATATATATGCATATAT"
    motifs_to_find = ["ATAT", "TATA", "GCAT", "ATG"]

    print(f"Sequence: {dna}")
    print(f"Length:   {len(dna)} bp")
    print()

    for motif in motifs_to_find:
        positions = find_motif(dna, motif)
        print(f"Motif '{motif}': {len(positions)} non-overlapping occurrence(s)")
        print(f"  Positions: {positions}")

        # Show context
        results = find_motif_with_context(dna, motif, context=3)
        for r in results:
            left = r["left_flank"].rjust(3, ".")
            right = r["right_flank"].ljust(3, ".")
            print(f"  ...{left}[{r['match']}]{right}...  (pos {r['position']})")
        print()
