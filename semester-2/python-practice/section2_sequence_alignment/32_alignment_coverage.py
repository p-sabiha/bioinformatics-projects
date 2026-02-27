"""
Problem 32: Calculate Alignment Coverage Percentage

Alignment coverage measures how much of a sequence (reference or query) is
covered by an alignment. This is important for:
    - Assessing the quality and completeness of a sequence alignment.
    - Determining if a read maps to a significant portion of a gene.
    - Filtering out partial or low-quality alignments.

Types of coverage:
    - Reference coverage: % of reference bases involved in the alignment.
    - Query coverage: % of query bases involved in the alignment.
    - Aligned coverage: % of alignment columns that are non-gap matches.
    - Depth coverage: How many reads cover each position (multi-read scenario).
"""


def alignment_coverage(
    aligned_ref: str,
    aligned_query: str,
    ref_length: int | None = None,
    query_length: int | None = None,
) -> dict:
    """
    Calculate various alignment coverage metrics.

    Args:
        aligned_ref: Aligned reference sequence (with gaps '-').
        aligned_query: Aligned query sequence (with gaps '-').
        ref_length: Total length of the reference. If None, uses ungapped ref length.
        query_length: Total length of the query. If None, uses ungapped query length.

    Returns:
        Dict with coverage metrics.
    """
    aln_length = len(aligned_ref)

    # Count ungapped bases
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    query_bases = sum(1 for c in aligned_query if c != "-")

    # Use provided lengths or fall back to ungapped lengths
    total_ref = ref_length if ref_length is not None else ref_bases
    total_query = query_length if query_length is not None else query_bases

    # Count matches, mismatches, gaps
    matches = 0
    mismatches = 0
    gap_in_ref = 0
    gap_in_query = 0

    for i in range(aln_length):
        r = aligned_ref[i]
        q = aligned_query[i]
        if r == "-":
            gap_in_ref += 1
        elif q == "-":
            gap_in_query += 1
        elif r == q:
            matches += 1
        else:
            mismatches += 1

    aligned_pairs = matches + mismatches  # columns where both have a base

    return {
        "alignment_length": aln_length,
        "ref_bases_in_alignment": ref_bases,
        "query_bases_in_alignment": query_bases,
        "total_ref_length": total_ref,
        "total_query_length": total_query,
        "matches": matches,
        "mismatches": mismatches,
        "gaps_in_ref": gap_in_ref,
        "gaps_in_query": gap_in_query,
        "aligned_pairs": aligned_pairs,
        # Coverage percentages
        "ref_coverage_pct": (ref_bases / total_ref * 100) if total_ref > 0 else 0,
        "query_coverage_pct": (query_bases / total_query * 100) if total_query > 0 else 0,
        "identity_pct": (matches / aligned_pairs * 100) if aligned_pairs > 0 else 0,
        "aligned_fraction_pct": (aligned_pairs / aln_length * 100) if aln_length > 0 else 0,
    }


def per_position_coverage(
    reference: str,
    alignments: list[tuple[int, str, str]],
) -> list[int]:
    """
    Calculate depth of coverage at each position of the reference,
    given multiple read alignments.

    Args:
        reference: The full reference sequence.
        alignments: List of (start_pos, aligned_ref, aligned_read) tuples.
                    start_pos is the 0-indexed position in the reference
                    where the alignment begins.

    Returns:
        List of coverage depths, one per reference position.
    """
    coverage = [0] * len(reference)

    for start_pos, aligned_ref, aligned_read in alignments:
        ref_pos = start_pos
        for i in range(len(aligned_ref)):
            if aligned_ref[i] != "-":
                # This alignment column maps to a reference position
                if aligned_read[i] != "-":
                    # The read covers this reference position
                    if 0 <= ref_pos < len(reference):
                        coverage[ref_pos] += 1
                ref_pos += 1

    return coverage


def coverage_summary(coverage: list[int]) -> dict:
    """
    Summarize a coverage depth profile.

    Args:
        coverage: List of depth values per position.

    Returns:
        Dict with summary statistics.
    """
    total = len(coverage)
    if total == 0:
        return {"length": 0, "mean": 0, "min": 0, "max": 0, "covered": 0, "pct_covered": 0}

    covered = sum(1 for d in coverage if d > 0)
    return {
        "length": total,
        "mean_depth": sum(coverage) / total,
        "min_depth": min(coverage),
        "max_depth": max(coverage),
        "covered_positions": covered,
        "uncovered_positions": total - covered,
        "pct_covered": covered / total * 100,
    }


def print_coverage_histogram(coverage: list[int], width: int = 50) -> None:
    """Print a simple text-based coverage histogram."""
    if not coverage:
        print("  (no coverage data)")
        return

    max_depth = max(coverage) if coverage else 1
    if max_depth == 0:
        max_depth = 1

    # Bin into groups for compact display
    bin_size = max(1, len(coverage) // width)
    bins = []
    for i in range(0, len(coverage), bin_size):
        chunk = coverage[i:i + bin_size]
        bins.append(sum(chunk) / len(chunk))

    max_bar = 30
    for i, avg_depth in enumerate(bins):
        bar_len = int(avg_depth / max_depth * max_bar)
        bar = "#" * bar_len
        pos_start = i * bin_size
        print(f"  {pos_start:>5}: {bar} ({avg_depth:.1f}x)")


if __name__ == "__main__":
    # --- Example 1: Single alignment coverage ---
    print("=" * 60)
    print("Alignment Coverage Calculator")
    print("=" * 60)

    # A read aligned to a portion of a reference
    aligned_ref   = "ATCGATCG--ATCG"
    aligned_query = "ATCGATCGCCATCG"
    total_ref_length = 100  # full reference is 100bp, but alignment covers only 12bp

    print(f"\nAligned Reference: {aligned_ref}")
    print(f"Aligned Query:     {aligned_query}")
    print(f"Total reference length: {total_ref_length}")

    cov = alignment_coverage(aligned_ref, aligned_query, ref_length=total_ref_length)

    print(f"\nCoverage Metrics:")
    print(f"  Alignment length:     {cov['alignment_length']}")
    print(f"  Ref bases in alignment:  {cov['ref_bases_in_alignment']}")
    print(f"  Query bases in alignment: {cov['query_bases_in_alignment']}")
    print(f"  Matches:              {cov['matches']}")
    print(f"  Mismatches:           {cov['mismatches']}")
    print(f"  Gaps in reference:    {cov['gaps_in_ref']}")
    print(f"  Gaps in query:        {cov['gaps_in_query']}")
    print(f"  Reference coverage:   {cov['ref_coverage_pct']:.1f}%")
    print(f"  Query coverage:       {cov['query_coverage_pct']:.1f}%")
    print(f"  Sequence identity:    {cov['identity_pct']:.1f}%")
    print(f"  Aligned fraction:     {cov['aligned_fraction_pct']:.1f}%")

    # --- Example 2: Multi-read depth coverage ---
    print(f"\n{'=' * 60}")
    print("Depth of Coverage (Multiple Reads)")
    print(f"{'=' * 60}")

    reference = "ATCGATCGATCGATCGATCG"  # 20bp reference
    #            01234567890123456789

    # Simulate multiple reads mapping to different positions
    reads = [
        # (start_pos, aligned_ref_fragment, aligned_read)
        (0,  "ATCGATCG", "ATCGATCG"),        # read 1: covers 0-7
        (2,  "CGATCG", "CGATCG"),            # read 2: covers 2-7
        (5,  "TCGATCGATCG", "TCGATCGATCG"),  # read 3: covers 5-15
        (10, "ATCGATCGATCG", "ATCGATCGATCG"),# read 4: covers 10-19 (adjusted)
        (8,  "CGATCG", "CGATCG"),            # read 5: covers 8-13
    ]

    print(f"\nReference: {reference}")
    print(f"           {''.join(str(i % 10) for i in range(len(reference)))}")

    print(f"\nReads mapped:")
    for i, (start, aln_r, aln_q) in enumerate(reads):
        padding = " " * start
        print(f"  Read {i+1}: {padding}{aln_q}  (start={start})")

    depth = per_position_coverage(reference, reads)
    print(f"\nDepth at each position:")
    depth_line = "".join(str(min(d, 9)) for d in depth)  # cap at 9 for display
    print(f"  Depth: {depth_line}")
    print(f"  Ref:   {reference}")

    summary = coverage_summary(depth)
    print(f"\nCoverage Summary:")
    print(f"  Reference length:     {summary['length']}")
    print(f"  Mean depth:           {summary['mean_depth']:.1f}x")
    print(f"  Min depth:            {summary['min_depth']}x")
    print(f"  Max depth:            {summary['max_depth']}x")
    print(f"  Covered positions:    {summary['covered_positions']}")
    print(f"  Uncovered positions:  {summary['uncovered_positions']}")
    print(f"  Percent covered:      {summary['pct_covered']:.1f}%")
