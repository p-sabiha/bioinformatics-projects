"""
Problem 24: Local Alignment - Smith-Waterman Algorithm

The Smith-Waterman algorithm finds the optimal LOCAL alignment between two
sequences. Unlike Needleman-Wunsch (global), it finds the best-matching
SUBSEQUENCES, which is useful for:
    - Finding conserved domains in otherwise divergent proteins.
    - Detecting partial matches or motifs.
    - Comparing sequences of very different lengths.

Key Differences from Needleman-Wunsch:
=============================================================================

1. INITIALIZATION:
   - First row and column are all ZEROS (not cumulative gap penalties).
   - This allows the alignment to start anywhere in the matrix.

2. MATRIX FILL:
   - Same as Needleman-Wunsch, BUT we add a FOURTH option: 0
   - dp[i][j] = max(diagonal, up, left, 0)
   - The zero "resets" the alignment, meaning poor-scoring prefixes
     are discarded rather than dragging the score down.

3. TRACEBACK:
   - Start from the HIGHEST SCORING CELL anywhere in the matrix
     (not necessarily the bottom-right corner).
   - Trace back until we hit a cell with score 0 (not top-left corner).
   - This gives us just the best-matching local region.

=============================================================================
"""


def smith_waterman(
    seq1: str,
    seq2: str,
    match_score: int = 2,
    mismatch_score: int = -1,
    gap_penalty: int = -1,
) -> tuple[str, str, int, tuple[int, int], tuple[int, int]]:
    """
    Perform local alignment using the Smith-Waterman algorithm.

    Args:
        seq1: First sequence to align.
        seq2: Second sequence to align.
        match_score: Score for matching characters.
        mismatch_score: Penalty for mismatching characters.
        gap_penalty: Penalty for introducing a gap.

    Returns:
        Tuple of:
            aligned_seq1: Aligned portion of seq1.
            aligned_seq2: Aligned portion of seq2.
            best_score: Score of the best local alignment.
            start_pos: (i, j) start position of the alignment in original seqs.
            end_pos: (i, j) end position of the alignment in original seqs.
    """
    m = len(seq1)
    n = len(seq2)

    # =========================================================================
    # PHASE 1: INITIALIZATION
    # All values start at 0 (key difference from Needleman-Wunsch).
    # This allows alignments to begin at any position.
    # =========================================================================
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    # No need to fill first row/column - they stay 0.

    # Track the position of the maximum score for traceback start
    max_score = 0
    max_pos = (0, 0)

    # =========================================================================
    # PHASE 2: MATRIX FILL
    # Same recurrence as NW, but with a floor of 0.
    # =========================================================================
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Score for aligning seq1[i-1] with seq2[j-1]
            if seq1[i - 1] == seq2[j - 1]:
                diag_score = dp[i - 1][j - 1] + match_score
            else:
                diag_score = dp[i - 1][j - 1] + mismatch_score

            # Score for gap in seq2
            up_score = dp[i - 1][j] + gap_penalty

            # Score for gap in seq1
            left_score = dp[i][j - 1] + gap_penalty

            # KEY DIFFERENCE: take max with 0 (no negative scores allowed)
            # This means we can "restart" the alignment at any position
            dp[i][j] = max(diag_score, up_score, left_score, 0)

            # Track the global maximum (where traceback will start)
            if dp[i][j] > max_score:
                max_score = dp[i][j]
                max_pos = (i, j)

    # =========================================================================
    # PHASE 3: TRACEBACK
    # Start from the HIGHEST scoring cell (not bottom-right).
    # Stop when we hit a cell with score 0 (not top-left).
    # =========================================================================
    aligned1 = []
    aligned2 = []
    i, j = max_pos
    end_pos = (i, j)  # end position in original sequences (1-indexed)

    # Trace back until score becomes 0
    while i > 0 and j > 0 and dp[i][j] > 0:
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
        elif dp[i][j] == dp[i - 1][j] + gap_penalty:
            # Up: gap in seq2
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        elif dp[i][j] == dp[i][j - 1] + gap_penalty:
            # Left: gap in seq1
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        else:
            break

    start_pos = (i + 1, j + 1)  # start position (1-indexed)

    # Reverse because we traced from end to start
    aligned1.reverse()
    aligned2.reverse()

    return "".join(aligned1), "".join(aligned2), max_score, start_pos, end_pos


def print_scoring_matrix(
    seq1: str,
    seq2: str,
    match_score: int = 2,
    mismatch_score: int = -1,
    gap_penalty: int = -1,
) -> None:
    """Print the Smith-Waterman scoring matrix for educational purposes."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    max_score = 0
    max_pos = (0, 0)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = dp[i - 1][j - 1] + match_score
            else:
                diag = dp[i - 1][j - 1] + mismatch_score
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diag, up, left, 0)
            if dp[i][j] > max_score:
                max_score = dp[i][j]
                max_pos = (i, j)

    # Print header
    header = "     -   " + "   ".join(f"{c:>2}" for c in seq2)
    print(header)
    for i in range(m + 1):
        label = seq1[i - 1] if i > 0 else "-"
        cells = []
        for j in range(n + 1):
            marker = "*" if (i, j) == max_pos else " "
            cells.append(f"{dp[i][j]:>2}{marker}")
        row = "  ".join(cells)
        print(f" {label:>2}  {row}")
    print(f"\n  * marks the highest score: {max_score} at position {max_pos}")


def format_alignment(aligned1: str, aligned2: str) -> str:
    """Create a visual representation of the local alignment."""
    middle = []
    for a, b in zip(aligned1, aligned2):
        if a == b:
            middle.append("|")
        elif a == "-" or b == "-":
            middle.append(" ")
        else:
            middle.append(".")
    return f"  {aligned1}\n  {''.join(middle)}\n  {aligned2}"


if __name__ == "__main__":
    # --- Example 1: Finding a local match within longer sequences ---
    seq1 = "GGTTGACTA"
    seq2 = "TGTTACGG"

    print("=" * 60)
    print("Local Alignment: Smith-Waterman Algorithm")
    print("=" * 60)
    print(f"Sequence 1: {seq1}")
    print(f"Sequence 2: {seq2}")
    print(f"Scoring: match=+2, mismatch=-1, gap=-1")

    print("\nScoring Matrix:")
    print_scoring_matrix(seq1, seq2)

    aln1, aln2, score, start, end = smith_waterman(seq1, seq2)
    print(f"\nBest Local Alignment (score = {score}):")
    print(format_alignment(aln1, aln2))
    print(f"  Seq1 region: positions {start[0]} to {end[0]}")
    print(f"  Seq2 region: positions {start[1]} to {end[1]}")

    # --- Example 2: Finding a motif in a longer sequence ---
    print("\n" + "=" * 60)
    print("Finding a short motif in a longer sequence:")
    long_seq = "AACCGGTTAACCGGTTAACCGGTT"
    motif = "CCGGTT"
    print(f"Long sequence: {long_seq}")
    print(f"Motif:         {motif}")

    aln1, aln2, score, start, end = smith_waterman(long_seq, motif)
    print(f"\nBest Local Alignment (score = {score}):")
    print(format_alignment(aln1, aln2))
    print(f"  Found at positions {start[0]}-{end[0]} in the long sequence")

    # --- Example 3: Sequences with a conserved middle region ---
    print("\n" + "=" * 60)
    print("Sequences sharing only a conserved middle region:")
    seq3 = "XXXXATCGATCGXXXX"
    seq4 = "YYYYATCGATCGYYYY"
    print(f"Sequence 1: {seq3}")
    print(f"Sequence 2: {seq4}")

    aln3, aln4, score3, start3, end3 = smith_waterman(seq3, seq4)
    print(f"\nBest Local Alignment (score = {score3}):")
    print(format_alignment(aln3, aln4))
    print(f"  Seq1 region: positions {start3[0]} to {end3[0]}")
    print(f"  Seq2 region: positions {start3[1]} to {end3[1]}")
