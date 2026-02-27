"""
Problem 23: Global Alignment - Needleman-Wunsch Algorithm

The Needleman-Wunsch algorithm finds the GLOBAL optimal alignment between two
sequences. "Global" means we align the sequences end-to-end (every character
in both sequences must be part of the alignment).

Algorithm Overview (3 phases):
=============================================================================

PHASE 1 - INITIALIZATION:
    Create an (m+1) x (n+1) scoring matrix.
    - First row and column are filled with cumulative gap penalties.
    - dp[0][0] = 0
    - dp[i][0] = i * gap_penalty   (gaps in seq2)
    - dp[0][j] = j * gap_penalty   (gaps in seq1)

PHASE 2 - MATRIX FILL:
    For each cell dp[i][j], compute the maximum score from three directions:
    - DIAGONAL (dp[i-1][j-1]): match/mismatch + score(seq1[i-1], seq2[j-1])
    - UP       (dp[i-1][j]):   gap in seq2 + gap_penalty
    - LEFT     (dp[i][j-1]):   gap in seq1 + gap_penalty
    Take the MAXIMUM of these three values.

PHASE 3 - TRACEBACK:
    Start at dp[m][n] (bottom-right corner) and trace back to dp[0][0]
    (top-left corner) by following the path of optimal choices.
    - Diagonal -> align seq1[i-1] with seq2[j-1]
    - Up       -> align seq1[i-1] with gap '-'
    - Left     -> align gap '-' with seq2[j-1]

Scoring:
    - Match:    +1 (or custom)
    - Mismatch: -1 (or custom)
    - Gap:      -2 (or custom)
=============================================================================
"""


def needleman_wunsch(
    seq1: str,
    seq2: str,
    match_score: int = 1,
    mismatch_score: int = -1,
    gap_penalty: int = -2,
) -> tuple[str, str, int]:
    """
    Perform global alignment using the Needleman-Wunsch algorithm.

    Args:
        seq1: First sequence to align.
        seq2: Second sequence to align.
        match_score: Score for matching characters.
        mismatch_score: Penalty for mismatching characters.
        gap_penalty: Penalty for introducing a gap.

    Returns:
        Tuple of (aligned_seq1, aligned_seq2, alignment_score).
    """
    m = len(seq1)
    n = len(seq2)

    # =========================================================================
    # PHASE 1: INITIALIZATION
    # Create the scoring matrix and fill base cases.
    # =========================================================================
    # dp[i][j] = best alignment score for seq1[:i] vs seq2[:j]
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    # First column: aligning seq1[:i] with empty seq2 requires i gaps
    for i in range(m + 1):
        dp[i][0] = i * gap_penalty

    # First row: aligning empty seq1 with seq2[:j] requires j gaps
    for j in range(n + 1):
        dp[0][j] = j * gap_penalty

    # =========================================================================
    # PHASE 2: MATRIX FILL
    # For each cell, pick the best score from three directions.
    # =========================================================================
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Score for aligning seq1[i-1] with seq2[j-1]
            if seq1[i - 1] == seq2[j - 1]:
                diag_score = dp[i - 1][j - 1] + match_score
            else:
                diag_score = dp[i - 1][j - 1] + mismatch_score

            # Score for gap in seq2 (move down = consume seq1 char, skip seq2)
            up_score = dp[i - 1][j] + gap_penalty

            # Score for gap in seq1 (move right = skip seq1, consume seq2 char)
            left_score = dp[i][j - 1] + gap_penalty

            # Take the maximum of all three options
            dp[i][j] = max(diag_score, up_score, left_score)

    # =========================================================================
    # PHASE 3: TRACEBACK
    # Start from bottom-right, trace back to top-left to build the alignment.
    # =========================================================================
    aligned1 = []
    aligned2 = []
    i, j = m, n

    while i > 0 or j > 0:
        if i > 0 and j > 0:
            # Check if we came from the diagonal
            if seq1[i - 1] == seq2[j - 1]:
                score = match_score
            else:
                score = mismatch_score

            if dp[i][j] == dp[i - 1][j - 1] + score:
                # Diagonal: align both characters
                aligned1.append(seq1[i - 1])
                aligned2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue

        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_penalty:
            # Up: gap in seq2
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        elif j > 0 and dp[i][j] == dp[i][j - 1] + gap_penalty:
            # Left: gap in seq1
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        else:
            # Fallback (should not reach here in correct implementation)
            break

    # Reverse because we traced from end to start
    aligned1.reverse()
    aligned2.reverse()

    alignment_score = dp[m][n]
    return "".join(aligned1), "".join(aligned2), alignment_score


def print_scoring_matrix(
    seq1: str,
    seq2: str,
    match_score: int = 1,
    mismatch_score: int = -1,
    gap_penalty: int = -2,
) -> None:
    """Print the complete scoring matrix for educational purposes."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap_penalty
    for j in range(n + 1):
        dp[0][j] = j * gap_penalty

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = dp[i - 1][j - 1] + match_score
            else:
                diag = dp[i - 1][j - 1] + mismatch_score
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diag, up, left)

    # Print header
    header = "     -   " + "   ".join(f"{c:>2}" for c in seq2)
    print(header)
    for i in range(m + 1):
        label = seq1[i - 1] if i > 0 else "-"
        row = "   ".join(f"{dp[i][j]:>2}" for j in range(n + 1))
        print(f" {label:>2}  {row}")


def format_alignment(aligned1: str, aligned2: str) -> str:
    """Create a visual representation of the alignment."""
    middle = []
    for a, b in zip(aligned1, aligned2):
        if a == b:
            middle.append("|")    # match
        elif a == "-" or b == "-":
            middle.append(" ")    # gap
        else:
            middle.append(".")    # mismatch
    return f"  {aligned1}\n  {''.join(middle)}\n  {aligned2}"


if __name__ == "__main__":
    # --- Example 1: Basic DNA alignment ---
    seq1 = "AGTACGCA"
    seq2 = "TATGC"

    print("=" * 60)
    print("Global Alignment: Needleman-Wunsch Algorithm")
    print("=" * 60)
    print(f"Sequence 1: {seq1}")
    print(f"Sequence 2: {seq2}")
    print(f"Scoring: match=+1, mismatch=-1, gap=-2")

    print("\nScoring Matrix:")
    print_scoring_matrix(seq1, seq2)

    aln1, aln2, score = needleman_wunsch(seq1, seq2)
    print(f"\nOptimal Global Alignment (score = {score}):")
    print(format_alignment(aln1, aln2))

    # --- Example 2: With different scoring ---
    print("\n" + "=" * 60)
    seq3 = "GCATGCG"
    seq4 = "GATTACA"
    print(f"Sequence 1: {seq3}")
    print(f"Sequence 2: {seq4}")
    print(f"Scoring: match=+2, mismatch=-1, gap=-1")

    aln3, aln4, score2 = needleman_wunsch(
        seq3, seq4, match_score=2, mismatch_score=-1, gap_penalty=-1
    )
    print(f"\nOptimal Global Alignment (score = {score2}):")
    print(format_alignment(aln3, aln4))

    # --- Example 3: Identical sequences ---
    print("\n" + "=" * 60)
    seq5 = "ATCG"
    seq6 = "ATCG"
    aln5, aln6, score3 = needleman_wunsch(seq5, seq6)
    print(f"Sequence 1: {seq5}")
    print(f"Sequence 2: {seq6}")
    print(f"\nOptimal Global Alignment (score = {score3}):")
    print(format_alignment(aln5, aln6))
    print("  (Perfect match - score equals sequence length)")
