"""
Problem 18: Calculate Percent Identity Between Sequences
==========================================================
Given two aligned sequences, calculate the percent identity.

Concept:
    Percent identity is one of the most common measures of sequence
    similarity. It tells you what fraction of positions are identical
    between two aligned sequences.

    Formula:
      % Identity = (number of identical positions / alignment length) * 100

    Important considerations:
    - Sequences must be aligned (same length, gaps represented as '-')
    - Gap handling varies: you can count gap-gap columns or exclude them
    - In BLAST, percent identity excludes gap-gap columns
    - Higher % identity generally means closer evolutionary relationship

    Rules of thumb:
    - >70% identity: likely same function (for proteins)
    - >30% identity: likely same fold (for proteins)
    - <25% identity: "twilight zone" - hard to determine homology
"""


def percent_identity(
    seq1: str,
    seq2: str,
    ignore_gaps: bool = True,
) -> float:
    """Calculate percent identity between two aligned sequences.

    Args:
        seq1: First aligned sequence (may contain '-' for gaps).
        seq2: Second aligned sequence (same length as seq1).
        ignore_gaps: If True, positions where both sequences have gaps
                     are excluded from the calculation.

    Returns:
        Percent identity (0.0 to 100.0).

    Raises:
        ValueError: If sequences have different lengths.
    """
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Aligned sequences must be the same length: {len(seq1)} vs {len(seq2)}"
        )
    seq1 = seq1.upper()
    seq2 = seq2.upper()

    identical = 0
    compared = 0

    for a, b in zip(seq1, seq2):
        if ignore_gaps and a == "-" and b == "-":
            continue  # Skip gap-gap columns
        compared += 1
        if a == b:
            identical += 1

    if compared == 0:
        return 0.0
    return (identical / compared) * 100


def alignment_statistics(seq1: str, seq2: str) -> dict:
    """Calculate detailed alignment statistics.

    Returns:
        Dict with 'identical', 'mismatches', 'gaps', 'length',
        'percent_identity', 'percent_gaps'.
    """
    if len(seq1) != len(seq2):
        raise ValueError("Aligned sequences must be the same length")
    seq1 = seq1.upper()
    seq2 = seq2.upper()

    identical = 0
    mismatches = 0
    gap_positions = 0
    length = len(seq1)

    for a, b in zip(seq1, seq2):
        if a == "-" or b == "-":
            gap_positions += 1
        elif a == b:
            identical += 1
        else:
            mismatches += 1

    compared = length - gap_positions  # Positions without any gaps
    pct_identity = (identical / compared * 100) if compared > 0 else 0.0
    pct_gaps = (gap_positions / length * 100) if length > 0 else 0.0

    return {
        "length": length,
        "identical": identical,
        "mismatches": mismatches,
        "gaps": gap_positions,
        "compared": compared,
        "percent_identity": pct_identity,
        "percent_gaps": pct_gaps,
    }


if __name__ == "__main__":
    # Simulated pairwise alignments (sequences with gaps)
    alignments = [
        ("ATGCGATCGA", "ATGCGATCGA", "Identical"),
        ("ATGCGATCGA", "ATGCAATCGA", "1 mismatch"),
        ("ATGC-ATCGA", "ATGCGATCGA", "1 gap"),
        ("ATG--ATCGA", "ATGCGATCGA", "2 gaps"),
        ("ATGCGA-CGA", "AT-CGATCGA", "Gaps in both"),
        ("MAEGEITTFT", "MA-GEITTFT", "Protein alignment"),
    ]

    for seq1, seq2, label in alignments:
        stats = alignment_statistics(seq1, seq2)

        # Build match line
        match_line = []
        for a, b in zip(seq1.upper(), seq2.upper()):
            if a == b and a != "-":
                match_line.append("|")
            elif a == "-" or b == "-":
                match_line.append(" ")
            else:
                match_line.append(".")
        match_str = "".join(match_line)

        print(f"--- {label} ---")
        print(f"  Seq 1: {seq1}")
        print(f"         {match_str}")
        print(f"  Seq 2: {seq2}")
        print(f"  Identical:   {stats['identical']}/{stats['compared']} positions")
        print(f"  Mismatches:  {stats['mismatches']}")
        print(f"  Gaps:        {stats['gaps']}")
        print(f"  % Identity:  {stats['percent_identity']:.1f}%")
        print(f"  % Gaps:      {stats['percent_gaps']:.1f}%")
        print()
