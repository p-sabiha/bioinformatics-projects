"""
Problem 33: Extract Mismatched Bases Between Aligned Sequences

Mismatches between aligned sequences represent point mutations (substitutions).
Extracting and analyzing mismatches is critical for:
    - Variant calling (SNP detection).
    - Measuring sequence divergence.
    - Identifying mutation hotspots.
    - Distinguishing transitions from transversions.

This script:
    1. Identifies all mismatched positions in an alignment.
    2. Classifies mismatches (transition vs transversion for DNA).
    3. Computes mismatch statistics.
    4. Reports mismatches with context.
"""

# Purines and pyrimidines for transition/transversion classification
PURINES = {"A", "G"}
PYRIMIDINES = {"C", "T"}


def is_transition(base1: str, base2: str) -> bool:
    """
    Check if a substitution is a transition.
    Transition: purine <-> purine OR pyrimidine <-> pyrimidine.
    """
    return (
        (base1 in PURINES and base2 in PURINES) or
        (base1 in PYRIMIDINES and base2 in PYRIMIDINES)
    )


def is_transversion(base1: str, base2: str) -> bool:
    """
    Check if a substitution is a transversion.
    Transversion: purine <-> pyrimidine.
    """
    return (
        (base1 in PURINES and base2 in PYRIMIDINES) or
        (base1 in PYRIMIDINES and base2 in PURINES)
    )


def extract_mismatches(
    aligned_seq1: str,
    aligned_seq2: str,
    seq1_name: str = "Seq1",
    seq2_name: str = "Seq2",
    context_size: int = 3,
) -> list[dict]:
    """
    Extract all mismatched positions from an alignment.

    Args:
        aligned_seq1: First aligned sequence.
        aligned_seq2: Second aligned sequence.
        seq1_name: Name for the first sequence.
        seq2_name: Name for the second sequence.
        context_size: Number of flanking bases to include for context.

    Returns:
        List of mismatch dicts with keys:
            aln_pos: Position in the alignment.
            base1: Base from seq1.
            base2: Base from seq2.
            mutation_type: 'transition' or 'transversion' (DNA only) or 'substitution'.
            mutation_notation: e.g., "A>G".
            context_seq1: Flanking context from seq1.
            context_seq2: Flanking context from seq2.
    """
    if len(aligned_seq1) != len(aligned_seq2):
        raise ValueError("Aligned sequences must have the same length.")

    mismatches = []
    for i in range(len(aligned_seq1)):
        b1 = aligned_seq1[i]
        b2 = aligned_seq2[i]

        # Skip gaps and matches
        if b1 == "-" or b2 == "-" or b1 == b2:
            continue

        # Classify the mutation
        if is_transition(b1, b2):
            mut_type = "transition"
        elif is_transversion(b1, b2):
            mut_type = "transversion"
        else:
            mut_type = "substitution"

        # Extract context
        ctx_start = max(0, i - context_size)
        ctx_end = min(len(aligned_seq1), i + context_size + 1)
        ctx1 = aligned_seq1[ctx_start:ctx_end]
        ctx2 = aligned_seq2[ctx_start:ctx_end]

        # Mark the mismatch position in context
        offset = i - ctx_start
        ctx1_marked = ctx1[:offset] + f"[{ctx1[offset]}]" + ctx1[offset + 1:]
        ctx2_marked = ctx2[:offset] + f"[{ctx2[offset]}]" + ctx2[offset + 1:]

        mismatches.append({
            "aln_pos": i,
            "base1": b1,
            "base2": b2,
            "mutation_type": mut_type,
            "mutation_notation": f"{b1}>{b2}",
            "context_seq1": ctx1_marked,
            "context_seq2": ctx2_marked,
        })

    return mismatches


def mismatch_statistics(mismatches: list[dict]) -> dict:
    """
    Compute statistics about the extracted mismatches.

    Returns:
        Dict with counts and ratios.
    """
    total = len(mismatches)
    transitions = sum(1 for m in mismatches if m["mutation_type"] == "transition")
    transversions = sum(1 for m in mismatches if m["mutation_type"] == "transversion")

    # Count each specific mutation type
    mutation_counts: dict[str, int] = {}
    for m in mismatches:
        notation = m["mutation_notation"]
        mutation_counts[notation] = mutation_counts.get(notation, 0) + 1

    return {
        "total_mismatches": total,
        "transitions": transitions,
        "transversions": transversions,
        "ti_tv_ratio": transitions / transversions if transversions > 0 else float("inf"),
        "mutation_spectrum": dict(sorted(mutation_counts.items())),
    }


def mismatch_density(
    aligned_seq1: str,
    aligned_seq2: str,
    window_size: int = 10,
) -> list[tuple[int, int]]:
    """
    Calculate mismatch density across the alignment using a sliding window.

    Args:
        aligned_seq1: First aligned sequence.
        aligned_seq2: Second aligned sequence.
        window_size: Size of the sliding window.

    Returns:
        List of (window_start, mismatch_count) tuples.
    """
    densities = []
    aln_len = len(aligned_seq1)

    for start in range(0, aln_len - window_size + 1, window_size):
        end = min(start + window_size, aln_len)
        count = 0
        for i in range(start, end):
            b1 = aligned_seq1[i]
            b2 = aligned_seq2[i]
            if b1 != "-" and b2 != "-" and b1 != b2:
                count += 1
        densities.append((start, count))

    return densities


if __name__ == "__main__":
    # --- Example 1: DNA mismatch extraction ---
    print("=" * 60)
    print("Extract Mismatches Between Aligned Sequences")
    print("=" * 60)

    ref_aligned = "ATCGATCGATCGATCGATCG"
    qry_aligned = "ATCAATCGTTCGAACGATCG"
    #                 ^      ^     ^

    print(f"\nReference: {ref_aligned}")
    print(f"Query:     {qry_aligned}")

    # Visual match line
    match_line = ""
    for a, b in zip(ref_aligned, qry_aligned):
        if a == b:
            match_line += "|"
        elif a == "-" or b == "-":
            match_line += " "
        else:
            match_line += "X"
    print(f"           {match_line}")

    mismatches = extract_mismatches(ref_aligned, qry_aligned, "Reference", "Query")

    print(f"\nFound {len(mismatches)} mismatch(es):")
    print(f"  {'Pos':>4}  {'Ref':>3}  {'Qry':>3}  {'Change':>6}  {'Type':>13}  Context")
    print(f"  {'---':>4}  {'---':>3}  {'---':>3}  {'------':>6}  {'----':>13}  -------")
    for m in mismatches:
        print(f"  {m['aln_pos']:>4}  {m['base1']:>3}  {m['base2']:>3}  "
              f"{m['mutation_notation']:>6}  {m['mutation_type']:>13}  "
              f"Ref: {m['context_seq1']}  Qry: {m['context_seq2']}")

    # --- Statistics ---
    stats = mismatch_statistics(mismatches)
    print(f"\nMismatch Statistics:")
    print(f"  Total mismatches:  {stats['total_mismatches']}")
    print(f"  Transitions:       {stats['transitions']}")
    print(f"  Transversions:     {stats['transversions']}")
    ti_tv = stats['ti_tv_ratio']
    ti_tv_str = f"{ti_tv:.2f}" if ti_tv != float("inf") else "inf (no transversions)"
    print(f"  Ti/Tv ratio:       {ti_tv_str}")
    print(f"\n  Mutation Spectrum:")
    for mut, count in stats["mutation_spectrum"].items():
        bar = "#" * count
        print(f"    {mut}: {count}  {bar}")

    # --- Example 2: With gaps present ---
    print(f"\n{'=' * 60}")
    print("Mismatches in Gapped Alignment")
    print(f"{'=' * 60}")

    ref2 = "ATCG--ATCGATCG"
    qry2 = "ATCACCATCGATCA"
    #          ^  ^         ^

    print(f"\nReference: {ref2}")
    print(f"Query:     {qry2}")

    mm2 = extract_mismatches(ref2, qry2)
    print(f"\nMismatches (gaps are skipped):")
    for m in mm2:
        print(f"  Position {m['aln_pos']}: {m['mutation_notation']} ({m['mutation_type']})")

    # --- Example 3: Mismatch density ---
    print(f"\n{'=' * 60}")
    print("Mismatch Density Across Alignment")
    print(f"{'=' * 60}")

    # Create a longer alignment with clusters of mismatches
    long_ref = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
    long_qry = "ATCGATCGATCAATCAATCGATCGATCAATCAATCGATCG"
    #  mismatches clustered in    ^^^  ^^^            ^^^  ^^^

    print(f"\nReference: {long_ref}")
    print(f"Query:     {long_qry}")

    densities = mismatch_density(long_ref, long_qry, window_size=10)
    print(f"\nMismatch density (window=10):")
    for start, count in densities:
        bar = "#" * (count * 3)
        print(f"  Positions {start:>2}-{start + 9:>2}: {count} mismatches  {bar}")
