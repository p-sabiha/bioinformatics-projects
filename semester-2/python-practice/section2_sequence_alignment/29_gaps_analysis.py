"""
Problem 29: Identify Gaps and Gap Lengths in Aligned Sequences

In sequence alignments, gaps (represented as '-') indicate insertions or
deletions (indels). Analyzing gap patterns is important because:
    - Long gaps may indicate large structural rearrangements.
    - Gaps in conserved regions may signal important evolutionary events.
    - Gap frequency can indicate alignment quality.

This script:
    1. Identifies all gaps in each sequence of an alignment.
    2. Reports gap positions, lengths, and surrounding context.
    3. Computes gap statistics for the entire alignment.
"""


def find_gaps(sequence: str) -> list[dict]:
    """
    Find all gaps in a single aligned sequence.

    Args:
        sequence: An aligned sequence (gaps as '-').

    Returns:
        List of dicts with keys:
            start: Start position of the gap (0-indexed).
            end: End position (exclusive).
            length: Number of gap characters.
    """
    gaps = []
    i = 0
    while i < len(sequence):
        if sequence[i] == "-":
            start = i
            while i < len(sequence) and sequence[i] == "-":
                i += 1
            gaps.append({
                "start": start,
                "end": i,
                "length": i - start,
            })
        else:
            i += 1
    return gaps


def gap_context(sequence: str, gap_start: int, gap_end: int, flank: int = 3) -> str:
    """
    Get the sequence context around a gap.

    Args:
        sequence: The aligned sequence.
        gap_start: Start of the gap.
        gap_end: End of the gap (exclusive).
        flank: Number of flanking characters to show.

    Returns:
        String showing the gap with flanking context.
    """
    left_start = max(0, gap_start - flank)
    right_end = min(len(sequence), gap_end + flank)

    left_flank = sequence[left_start:gap_start]
    gap_str = sequence[gap_start:gap_end]
    right_flank = sequence[gap_end:right_end]

    return f"...{left_flank}[{gap_str}]{right_flank}..."


def alignment_gap_statistics(aligned_sequences: list[str], names: list[str] | None = None) -> dict:
    """
    Compute gap statistics across an entire alignment.

    Args:
        aligned_sequences: List of aligned sequences.
        names: Optional sequence names.

    Returns:
        Dict with alignment-wide gap statistics.
    """
    if names is None:
        names = [f"Seq{i+1}" for i in range(len(aligned_sequences))]

    aln_length = len(aligned_sequences[0]) if aligned_sequences else 0
    num_seqs = len(aligned_sequences)

    # Per-sequence stats
    per_seq = []
    all_gap_lengths = []

    for i, seq in enumerate(aligned_sequences):
        gaps = find_gaps(seq)
        total_gap_chars = sum(g["length"] for g in gaps)
        gap_lengths = [g["length"] for g in gaps]
        all_gap_lengths.extend(gap_lengths)

        per_seq.append({
            "name": names[i],
            "num_gaps": len(gaps),
            "total_gap_chars": total_gap_chars,
            "gap_fraction": total_gap_chars / aln_length if aln_length > 0 else 0,
            "gap_lengths": gap_lengths,
            "gaps": gaps,
        })

    # Column-wise gap analysis
    gap_columns = 0
    for col in range(aln_length):
        if any(seq[col] == "-" for seq in aligned_sequences):
            gap_columns += 1

    # All-gap columns (columns where every sequence has a gap)
    all_gap_columns = 0
    for col in range(aln_length):
        if all(seq[col] == "-" for seq in aligned_sequences):
            all_gap_columns += 1

    return {
        "alignment_length": aln_length,
        "num_sequences": num_seqs,
        "columns_with_gaps": gap_columns,
        "all_gap_columns": all_gap_columns,
        "gap_column_fraction": gap_columns / aln_length if aln_length > 0 else 0,
        "total_gaps_all_seqs": sum(s["num_gaps"] for s in per_seq),
        "mean_gap_length": (
            sum(all_gap_lengths) / len(all_gap_lengths) if all_gap_lengths else 0
        ),
        "max_gap_length": max(all_gap_lengths) if all_gap_lengths else 0,
        "min_gap_length": min(all_gap_lengths) if all_gap_lengths else 0,
        "per_sequence": per_seq,
    }


def gap_length_distribution(aligned_sequences: list[str]) -> dict[int, int]:
    """
    Compute the distribution of gap lengths across all sequences.

    Returns:
        Dict mapping gap_length -> count.
    """
    distribution: dict[int, int] = {}
    for seq in aligned_sequences:
        for gap in find_gaps(seq):
            length = gap["length"]
            distribution[length] = distribution.get(length, 0) + 1
    return dict(sorted(distribution.items()))


def find_shared_gap_columns(aligned_sequences: list[str]) -> list[int]:
    """
    Find columns where ALL sequences have a gap.
    These columns are typically alignment artifacts and can be removed.
    """
    if not aligned_sequences:
        return []
    aln_length = len(aligned_sequences[0])
    shared = []
    for col in range(aln_length):
        if all(seq[col] == "-" for seq in aligned_sequences):
            shared.append(col)
    return shared


if __name__ == "__main__":
    # --- Example 1: Analyze gaps in a multiple alignment ---
    print("=" * 60)
    print("Gap Analysis in Aligned Sequences")
    print("=" * 60)

    aligned = [
        "ATCG--ATCG-ATCG",
        "ATCGATAT---ATCG",
        "ATC---ATCGATCG-",
        "ATCGATCGATCGATCG",
    ]
    names = ["Human", "Chimp", "Mouse", "Dog"]

    print("\nAlignment:")
    for name, seq in zip(names, aligned):
        print(f"  {name:>6}: {seq}")

    print(f"\n{'=' * 60}")
    print("Per-Sequence Gap Analysis:")
    print(f"{'=' * 60}")

    for name, seq in zip(names, aligned):
        gaps = find_gaps(seq)
        print(f"\n  {name}:")
        if not gaps:
            print(f"    No gaps found.")
        else:
            for g in gaps:
                ctx = gap_context(seq, g["start"], g["end"])
                print(f"    Gap at positions {g['start']}-{g['end']-1}, "
                      f"length={g['length']}  Context: {ctx}")

    # --- Overall statistics ---
    print(f"\n{'=' * 60}")
    print("Alignment-Wide Gap Statistics:")
    print(f"{'=' * 60}")

    stats = alignment_gap_statistics(aligned, names)
    print(f"  Alignment length:      {stats['alignment_length']}")
    print(f"  Number of sequences:   {stats['num_sequences']}")
    print(f"  Columns with gaps:     {stats['columns_with_gaps']}")
    print(f"  All-gap columns:       {stats['all_gap_columns']}")
    print(f"  Gap column fraction:   {stats['gap_column_fraction']:.1%}")
    print(f"  Total gaps (all seqs): {stats['total_gaps_all_seqs']}")
    print(f"  Mean gap length:       {stats['mean_gap_length']:.1f}")
    print(f"  Max gap length:        {stats['max_gap_length']}")
    print(f"  Min gap length:        {stats['min_gap_length']}")

    # --- Gap length distribution ---
    print(f"\n{'=' * 60}")
    print("Gap Length Distribution:")
    print(f"{'=' * 60}")

    dist = gap_length_distribution(aligned)
    for length, count in dist.items():
        bar = "#" * count
        print(f"  Length {length}: {count} occurrence(s)  {bar}")

    # --- Example 2: Per-sequence summary table ---
    print(f"\n{'=' * 60}")
    print("Per-Sequence Summary:")
    print(f"{'=' * 60}")
    print(f"  {'Name':>6}  {'#Gaps':>5}  {'Gap chars':>9}  {'Gap %':>6}")
    print(f"  {'----':>6}  {'-----':>5}  {'---------':>9}  {'-----':>6}")
    for ps in stats["per_sequence"]:
        print(f"  {ps['name']:>6}  {ps['num_gaps']:>5}  "
              f"{ps['total_gap_chars']:>9}  {ps['gap_fraction']:>6.1%}")
