"""
Problem 28: Find Conserved Regions Across Multiple Sequences

Conserved regions are stretches of a sequence that remain unchanged (or
nearly unchanged) across multiple species or samples. These regions often
indicate functional importance - evolution preserves sequences that are
critical for survival.

This script:
    1. Takes multiple aligned sequences.
    2. Identifies columns where all (or most) sequences agree.
    3. Groups consecutive conserved columns into conserved regions.
    4. Reports the position, length, and sequence of each conserved region.

Conservation levels:
    - Strictly conserved: ALL sequences have the same base at that position.
    - Highly conserved: >= threshold fraction agree (e.g., 80%).
"""


def column_conservation(
    aligned_sequences: list[str],
) -> list[dict]:
    """
    Analyze conservation at each column of an alignment.

    Args:
        aligned_sequences: List of aligned sequences (same length, gaps as '-').

    Returns:
        List of dicts per column with keys:
            position: Column index (0-based).
            consensus: Most common character (excluding gaps).
            frequency: Fraction of sequences with the consensus character.
            is_gap: True if all characters are gaps.
            all_same: True if all non-gap characters are identical.
    """
    if not aligned_sequences:
        return []

    aln_length = len(aligned_sequences[0])
    num_seqs = len(aligned_sequences)
    columns = []

    for col in range(aln_length):
        chars = [seq[col] for seq in aligned_sequences if col < len(seq)]
        non_gap = [c for c in chars if c != "-"]

        if not non_gap:
            columns.append({
                "position": col,
                "consensus": "-",
                "frequency": 0.0,
                "is_gap": True,
                "all_same": False,
            })
            continue

        # Count character frequencies
        counts: dict[str, int] = {}
        for c in non_gap:
            counts[c] = counts.get(c, 0) + 1

        # Find the most common character
        consensus_char = max(counts, key=lambda x: counts[x])
        freq = counts[consensus_char] / num_seqs

        columns.append({
            "position": col,
            "consensus": consensus_char,
            "frequency": freq,
            "is_gap": False,
            "all_same": len(set(non_gap)) == 1,
        })

    return columns


def find_conserved_regions(
    aligned_sequences: list[str],
    threshold: float = 1.0,
    min_length: int = 1,
) -> list[dict]:
    """
    Find conserved regions in a multiple sequence alignment.

    Args:
        aligned_sequences: List of aligned sequences.
        threshold: Minimum fraction of sequences that must agree for a
                   column to be considered conserved (1.0 = strict, 0.8 = 80%).
        min_length: Minimum length of a conserved region to report.

    Returns:
        List of dicts with keys:
            start: Start position (0-indexed).
            end: End position (exclusive).
            length: Length of the conserved region.
            sequence: Consensus sequence of the region.
    """
    col_data = column_conservation(aligned_sequences)

    # Mark columns as conserved or not based on threshold
    conserved_cols = []
    for col in col_data:
        if not col["is_gap"] and col["frequency"] >= threshold:
            conserved_cols.append((col["position"], col["consensus"]))

    # Group consecutive conserved columns into regions
    if not conserved_cols:
        return []

    regions = []
    region_start = conserved_cols[0][0]
    region_chars = [conserved_cols[0][1]]

    for i in range(1, len(conserved_cols)):
        pos, char = conserved_cols[i]
        prev_pos = conserved_cols[i - 1][0]

        if pos == prev_pos + 1:
            # Consecutive - extend current region
            region_chars.append(char)
        else:
            # Gap - save current region and start new one
            if len(region_chars) >= min_length:
                regions.append({
                    "start": region_start,
                    "end": region_start + len(region_chars),
                    "length": len(region_chars),
                    "sequence": "".join(region_chars),
                })
            region_start = pos
            region_chars = [char]

    # Don't forget the last region
    if len(region_chars) >= min_length:
        regions.append({
            "start": region_start,
            "end": region_start + len(region_chars),
            "length": len(region_chars),
            "sequence": "".join(region_chars),
        })

    return regions


def conservation_score(aligned_sequences: list[str]) -> float:
    """
    Calculate the overall conservation score of an alignment.
    Returns the fraction of columns that are strictly conserved.
    """
    col_data = column_conservation(aligned_sequences)
    if not col_data:
        return 0.0
    non_gap_cols = [c for c in col_data if not c["is_gap"]]
    if not non_gap_cols:
        return 0.0
    strictly_conserved = sum(1 for c in non_gap_cols if c["all_same"])
    return strictly_conserved / len(non_gap_cols)


def print_conservation_map(
    aligned_sequences: list[str], names: list[str] | None = None
) -> None:
    """Print a visual conservation map of the alignment."""
    if names is None:
        names = [f"Seq{i+1}" for i in range(len(aligned_sequences))]

    max_name_len = max(len(n) for n in names)

    for name, seq in zip(names, aligned_sequences):
        print(f"  {name:>{max_name_len}}: {seq}")

    # Conservation line
    col_data = column_conservation(aligned_sequences)
    cons_line = ""
    for col in col_data:
        if col["is_gap"]:
            cons_line += " "
        elif col["all_same"]:
            cons_line += "*"
        elif col["frequency"] >= 0.75:
            cons_line += ":"
        elif col["frequency"] >= 0.5:
            cons_line += "."
        else:
            cons_line += " "

    print(f"  {'':>{max_name_len}}  {cons_line}")
    print(f"  {'':>{max_name_len}}  (* = fully conserved, : = >75%, . = >50%)")


if __name__ == "__main__":
    # --- Example 1: DNA sequences with conserved regions ---
    print("=" * 60)
    print("Finding Conserved Regions in Multiple Sequences")
    print("=" * 60)

    aligned_seqs = [
        "ATCGATCG-ATCGATCG",
        "ATCGATCG-TTCGATCG",
        "ATCGATCG-ATCGATCG",
        "ATCGATCG-CTCGATCG",
    ]
    names = ["Human", "Chimp", "Gorilla", "Orang"]

    print("\nAlignment:")
    print_conservation_map(aligned_seqs, names)

    # Strict conservation (100%)
    regions_strict = find_conserved_regions(aligned_seqs, threshold=1.0, min_length=2)
    print(f"\nStrictly conserved regions (100%, min length 2):")
    for r in regions_strict:
        print(f"  Position {r['start']}-{r['end']-1}: '{r['sequence']}' (length {r['length']})")

    # Relaxed conservation (75%)
    regions_relaxed = find_conserved_regions(aligned_seqs, threshold=0.75, min_length=2)
    print(f"\nConserved regions (>=75%, min length 2):")
    for r in regions_relaxed:
        print(f"  Position {r['start']}-{r['end']-1}: '{r['sequence']}' (length {r['length']})")

    overall = conservation_score(aligned_seqs)
    print(f"\nOverall conservation score: {overall:.1%}")

    # --- Example 2: Protein-like sequences ---
    print("\n" + "=" * 60)
    print("Protein Conservation Example")
    print("=" * 60)

    prot_seqs = [
        "MVLSPADKTNVK",
        "MVLSAADKTNVK",
        "MVLSGEDKTNAK",
        "MVLSEADKTNVK",
    ]
    prot_names = ["Alpha", "Beta", "Gamma", "Delta"]

    print("\nAlignment:")
    print_conservation_map(prot_seqs, prot_names)

    regions_prot = find_conserved_regions(prot_seqs, threshold=1.0, min_length=2)
    print(f"\nStrictly conserved regions:")
    for r in regions_prot:
        print(f"  Position {r['start']}-{r['end']-1}: '{r['sequence']}' (length {r['length']})")

    overall_prot = conservation_score(prot_seqs)
    print(f"\nOverall conservation score: {overall_prot:.1%}")

    # --- Example 3: Finding functional motifs ---
    print("\n" + "=" * 60)
    print("Finding Conserved Motifs")
    print("=" * 60)

    # Simulating sequences with a conserved binding site (GATA)
    motif_seqs = [
        "AACCGATAAGGTTTCC",
        "TTCCGATAAGCCTACC",
        "GGCCGATAAGTTAACC",
        "CCCCGATAAGAATTCC",
    ]
    print("\nLooking for conserved motifs in 4 sequences...")
    print_conservation_map(motif_seqs, [f"Seq{i+1}" for i in range(4)])

    motif_regions = find_conserved_regions(motif_seqs, threshold=1.0, min_length=3)
    print(f"\nConserved motifs found (min length 3):")
    for r in motif_regions:
        print(f"  Position {r['start']}-{r['end']-1}: '{r['sequence']}' "
              f"(length {r['length']})")
