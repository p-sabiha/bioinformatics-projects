"""
Problem 26: Detect Insertions and Deletions (Indels) Between Two Sequences

Indels (insertions and deletions) are fundamental types of mutations in
biological sequences. They are detected by aligning two sequences and
looking for gaps:
    - A gap in the REFERENCE sequence = INSERTION in the query.
    - A gap in the QUERY sequence = DELETION from the query.

This script:
    1. Aligns two sequences using a simple Needleman-Wunsch approach.
    2. Scans the alignment to detect and classify all indels.
    3. Reports each indel with its position, length, and type.
"""


def simple_global_align(
    seq1: str, seq2: str,
    match: int = 1, mismatch: int = -1, gap: int = -2,
) -> tuple[str, str]:
    """
    Perform a simple global alignment (Needleman-Wunsch) and return
    the aligned sequences.
    """
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = dp[i - 1][j - 1] + match
            else:
                diag = dp[i - 1][j - 1] + mismatch
            up = dp[i - 1][j] + gap
            left = dp[i][j - 1] + gap
            dp[i][j] = max(diag, up, left)

    # Traceback
    aligned1, aligned2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                aligned1.append(seq1[i - 1])
                aligned2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        elif j > 0:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        else:
            break

    aligned1.reverse()
    aligned2.reverse()
    return "".join(aligned1), "".join(aligned2)


def detect_indels(
    aligned_ref: str, aligned_query: str
) -> list[dict]:
    """
    Detect insertions and deletions from an alignment.

    Convention:
        - Gap in reference (aligned_ref has '-') = INSERTION in query
        - Gap in query (aligned_query has '-') = DELETION from query

    Args:
        aligned_ref: Aligned reference sequence (with gaps as '-').
        aligned_query: Aligned query sequence (with gaps as '-').

    Returns:
        List of dicts, each describing an indel with keys:
            type: 'insertion' or 'deletion'
            alignment_start: Start position in the alignment (0-indexed)
            alignment_end: End position (exclusive) in the alignment
            length: Number of bases inserted or deleted
            bases: The inserted or deleted bases
            ref_pos: Position in the ungapped reference
    """
    if len(aligned_ref) != len(aligned_query):
        raise ValueError("Aligned sequences must be the same length.")

    indels = []
    i = 0
    ref_pos = 0  # track position in the ungapped reference

    while i < len(aligned_ref):
        if aligned_ref[i] == "-":
            # Gap in reference -> INSERTION in query
            start = i
            bases = []
            while i < len(aligned_ref) and aligned_ref[i] == "-":
                bases.append(aligned_query[i])
                i += 1
            indels.append({
                "type": "insertion",
                "alignment_start": start,
                "alignment_end": i,
                "length": len(bases),
                "bases": "".join(bases),
                "ref_pos": ref_pos,
            })
        elif aligned_query[i] == "-":
            # Gap in query -> DELETION from query
            start = i
            bases = []
            while i < len(aligned_ref) and aligned_query[i] == "-":
                bases.append(aligned_ref[i])
                ref_pos += 1
                i += 1
            indels.append({
                "type": "deletion",
                "alignment_start": start,
                "alignment_end": i,
                "length": len(bases),
                "bases": "".join(bases),
                "ref_pos": ref_pos - len(bases),
            })
        else:
            ref_pos += 1
            i += 1

    return indels


def detect_indels_from_sequences(ref: str, query: str) -> tuple[str, str, list[dict]]:
    """
    Align two raw sequences and detect indels.

    Args:
        ref: Reference sequence (unaligned).
        query: Query sequence (unaligned).

    Returns:
        Tuple of (aligned_ref, aligned_query, list_of_indels).
    """
    aligned_ref, aligned_query = simple_global_align(ref, query)
    indels = detect_indels(aligned_ref, aligned_query)
    return aligned_ref, aligned_query, indels


def summarize_indels(indels: list[dict]) -> dict:
    """Summarize indel statistics."""
    insertions = [ind for ind in indels if ind["type"] == "insertion"]
    deletions = [ind for ind in indels if ind["type"] == "deletion"]
    return {
        "total_indels": len(indels),
        "insertions": len(insertions),
        "deletions": len(deletions),
        "total_inserted_bases": sum(ind["length"] for ind in insertions),
        "total_deleted_bases": sum(ind["length"] for ind in deletions),
    }


if __name__ == "__main__":
    # --- Example 1: Pre-aligned sequences ---
    print("=" * 60)
    print("Indel Detection from Pre-Aligned Sequences")
    print("=" * 60)

    ref_aligned = "ATCG--ATCGATCG"
    qry_aligned = "ATCGCCATCG--CG"
    #                  ^^ins     ^^del

    print(f"Reference: {ref_aligned}")
    print(f"Query:     {qry_aligned}")

    indels = detect_indels(ref_aligned, qry_aligned)

    print(f"\nDetected {len(indels)} indel(s):")
    for ind in indels:
        print(f"  {ind['type'].upper():>10}: "
              f"bases='{ind['bases']}', length={ind['length']}, "
              f"alignment pos={ind['alignment_start']}-{ind['alignment_end'] - 1}, "
              f"ref pos={ind['ref_pos']}")

    # --- Example 2: Detect indels from raw sequences ---
    print("\n" + "=" * 60)
    print("Indel Detection from Raw Sequences (auto-alignment)")
    print("=" * 60)

    reference = "ATCGATCGATCG"
    sample = "ATCGAATCGTCG"
    # Compared to ref: insertion of 'A' after pos 4, deletion of 'A' at pos 7

    print(f"Reference: {reference}")
    print(f"Sample:    {sample}")

    aln_ref, aln_qry, indels2 = detect_indels_from_sequences(reference, sample)

    print(f"\nAlignment:")
    print(f"  Ref: {aln_ref}")
    print(f"  Qry: {aln_qry}")

    print(f"\nDetected indels:")
    for ind in indels2:
        print(f"  {ind['type'].upper():>10}: bases='{ind['bases']}', "
              f"length={ind['length']}, ref_pos={ind['ref_pos']}")

    summary = summarize_indels(indels2)
    print(f"\nSummary: {summary}")

    # --- Example 3: Sequence with multiple indels ---
    print("\n" + "=" * 60)
    print("Multiple Indels Example")
    print("=" * 60)

    ref3 = "AAAAGGGGCCCCTTTT"
    qry3 = "AAAACCGGGGTTTT"
    # 'CC' deleted from middle, 'CC' inserted before GGGG area

    print(f"Reference: {ref3}")
    print(f"Query:     {qry3}")

    aln_r3, aln_q3, indels3 = detect_indels_from_sequences(ref3, qry3)
    print(f"\nAlignment:")
    print(f"  Ref: {aln_r3}")
    print(f"  Qry: {aln_q3}")

    print(f"\nDetected indels:")
    for ind in indels3:
        print(f"  {ind['type'].upper():>10}: bases='{ind['bases']}', "
              f"length={ind['length']}")

    summary3 = summarize_indels(indels3)
    print(f"\nSummary: {summary3}")
