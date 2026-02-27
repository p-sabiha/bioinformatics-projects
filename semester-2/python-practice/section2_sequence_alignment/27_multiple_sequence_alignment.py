"""
Problem 27: Simple Multiple Sequence Alignment (Star Alignment)

Multiple Sequence Alignment (MSA) aligns three or more sequences
simultaneously. The star alignment method is one of the simplest approaches:

Star Alignment Algorithm:
=============================================================================
1. Compute pairwise alignment scores between all pairs of sequences.
2. Select the "center" sequence (the one with the highest total pairwise
   score against all others - it's the most similar to all others).
3. Align each non-center sequence to the center sequence.
4. Merge all pairwise alignments into a single MSA by inserting gaps
   as needed so that the center sequence columns are consistent.

Limitation: Star alignment is a heuristic - it does not guarantee the
globally optimal MSA, but it is fast and easy to understand.
=============================================================================
"""


def pairwise_score(seq1: str, seq2: str, match: int = 1, mismatch: int = -1) -> int:
    """
    Simple pairwise score: count matches and mismatches over the
    minimum length, penalizing length differences.
    """
    min_len = min(len(seq1), len(seq2))
    score = 0
    for i in range(min_len):
        if seq1[i] == seq2[i]:
            score += match
        else:
            score += mismatch
    # Penalize length difference
    score -= abs(len(seq1) - len(seq2))
    return score


def needleman_wunsch(
    seq1: str, seq2: str,
    match: int = 1, mismatch: int = -1, gap: int = -2
) -> tuple[str, str, int]:
    """Needleman-Wunsch global alignment returning aligned seqs and score."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            dp[i][j] = max(
                dp[i - 1][j - 1] + s,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap,
            )

    # Traceback
    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                a1.append(seq1[i - 1])
                a2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
        elif j > 0:
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1
        else:
            break

    a1.reverse()
    a2.reverse()
    return "".join(a1), "".join(a2), dp[m][n]


def find_center_sequence(sequences: list[str]) -> int:
    """
    Find the center sequence (index) that has the highest total
    pairwise alignment score against all other sequences.
    """
    n = len(sequences)
    total_scores = [0] * n

    for i in range(n):
        for j in range(i + 1, n):
            _, _, score = needleman_wunsch(sequences[i], sequences[j])
            total_scores[i] += score
            total_scores[j] += score

    # Return index of the sequence with the highest total score
    best_idx = 0
    for i in range(1, n):
        if total_scores[i] > total_scores[best_idx]:
            best_idx = i

    return best_idx


def merge_into_msa(
    center_aligned: str, other_aligned: str, msa_center: str, msa_rows: list[str]
) -> tuple[str, list[str]]:
    """
    Merge a new pairwise alignment (center vs other) into the existing MSA.

    When the center sequence in the new pairwise alignment has a gap at a
    position where the MSA center does not, we must insert a gap column
    into the entire MSA.
    """
    new_center = []
    new_rows = [[] for _ in msa_rows]
    new_other = []

    i = 0  # index into msa_center
    j = 0  # index into center_aligned / other_aligned

    while i < len(msa_center) or j < len(center_aligned):
        if i < len(msa_center) and j < len(center_aligned):
            if msa_center[i] == "-" and center_aligned[j] == "-":
                # Both have gap - advance both
                new_center.append("-")
                for k in range(len(msa_rows)):
                    new_rows[k].append(msa_rows[k][i])
                new_other.append(other_aligned[j])
                i += 1
                j += 1
            elif msa_center[i] == "-":
                # MSA has a gap column here that the pairwise doesn't
                new_center.append("-")
                for k in range(len(msa_rows)):
                    new_rows[k].append(msa_rows[k][i])
                new_other.append("-")  # insert gap for the new sequence
                i += 1
            elif center_aligned[j] == "-":
                # Pairwise has a gap in center that MSA doesn't
                # Insert a gap column into the entire MSA
                new_center.append("-")
                for k in range(len(msa_rows)):
                    new_rows[k].append("-")
                new_other.append(other_aligned[j])
                j += 1
            else:
                # Both have a real character (should be the same)
                new_center.append(msa_center[i])
                for k in range(len(msa_rows)):
                    new_rows[k].append(msa_rows[k][i])
                new_other.append(other_aligned[j])
                i += 1
                j += 1
        elif i < len(msa_center):
            new_center.append(msa_center[i])
            for k in range(len(msa_rows)):
                new_rows[k].append(msa_rows[k][i])
            new_other.append("-")
            i += 1
        else:
            new_center.append("-")
            for k in range(len(msa_rows)):
                new_rows[k].append("-")
            new_other.append(other_aligned[j])
            j += 1

    result_rows = ["".join(row) for row in new_rows]
    result_rows.append("".join(new_other))
    return "".join(new_center), result_rows


def star_alignment(sequences: list[str], names: list[str] | None = None) -> list[tuple[str, str]]:
    """
    Perform multiple sequence alignment using the star method.

    Args:
        sequences: List of sequences to align.
        names: Optional list of names for each sequence.

    Returns:
        List of (name, aligned_sequence) tuples.
    """
    if names is None:
        names = [f"Seq{i+1}" for i in range(len(sequences))]

    if len(sequences) < 2:
        return [(names[0], sequences[0])]

    # Step 1: Find the center sequence
    center_idx = find_center_sequence(sequences)
    print(f"  Center sequence selected: {names[center_idx]} (index {center_idx})")

    # Step 2: Align each sequence to the center
    center_seq = sequences[center_idx]
    other_indices = [i for i in range(len(sequences)) if i != center_idx]

    # Initialize MSA with just the center
    msa_center = center_seq
    msa_rows: list[str] = []
    row_names: list[str] = []

    # Step 3: Merge each pairwise alignment into the MSA
    for idx in other_indices:
        aln_center, aln_other, _ = needleman_wunsch(center_seq, sequences[idx])
        msa_center, msa_rows = merge_into_msa(
            aln_center, aln_other, msa_center, msa_rows
        )
        row_names.append(names[idx])

    # Build result: center first, then others in order
    result = [(names[center_idx], msa_center)]
    for i, name in enumerate(row_names):
        result.append((name, msa_rows[i]))

    return result


def compute_conservation(msa: list[tuple[str, str]]) -> str:
    """Compute a conservation string: '*' for fully conserved, ':' for partial, '.' otherwise."""
    if not msa:
        return ""
    length = len(msa[0][1])
    conservation = []
    for col in range(length):
        chars = set()
        for _, seq in msa:
            if col < len(seq) and seq[col] != "-":
                chars.add(seq[col])
        if len(chars) == 1:
            conservation.append("*")
        elif len(chars) == 2:
            conservation.append(":")
        else:
            conservation.append(".")
    return "".join(conservation)


if __name__ == "__main__":
    # --- Example 1: Simple DNA MSA ---
    print("=" * 60)
    print("Multiple Sequence Alignment (Star Method)")
    print("=" * 60)

    sequences = [
        "ATCGTACG",
        "ATCGTAGG",
        "ATCGATACG",
        "ATCGTCG",
    ]
    names = ["Human", "Chimp", "Gorilla", "Mouse"]

    print(f"\nInput sequences:")
    for name, seq in zip(names, sequences):
        print(f"  {name:>8}: {seq}")

    print(f"\nPerforming star alignment...")
    msa = star_alignment(sequences, names)

    print(f"\nMultiple Sequence Alignment:")
    for name, aligned in msa:
        print(f"  {name:>8}: {aligned}")

    cons = compute_conservation(msa)
    print(f"  {'':>8}  {cons}")
    print(f"  (* = fully conserved, : = partially conserved)")

    # --- Example 2: Protein-like sequences ---
    print("\n" + "=" * 60)
    print("Protein-like MSA Example")
    print("=" * 60)

    prot_seqs = [
        "MVLSPADKT",
        "MVLSAADKT",
        "MVLSGEDKT",
        "MVLSEADKT",
    ]
    prot_names = ["Alpha", "Beta", "Gamma", "Delta"]

    print(f"\nInput sequences:")
    for name, seq in zip(prot_names, prot_seqs):
        print(f"  {name:>8}: {seq}")

    print(f"\nPerforming star alignment...")
    msa2 = star_alignment(prot_seqs, prot_names)

    print(f"\nMultiple Sequence Alignment:")
    for name, aligned in msa2:
        print(f"  {name:>8}: {aligned}")

    cons2 = compute_conservation(msa2)
    print(f"  {'':>8}  {cons2}")
