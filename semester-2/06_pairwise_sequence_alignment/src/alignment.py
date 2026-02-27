#!/usr/bin/env python3
"""
Pairwise Sequence Alignment
=============================
Implements two foundational dynamic programming alignment algorithms:

  1. Needleman-Wunsch  — Global alignment (end-to-end)
  2. Smith-Waterman     — Local alignment (best matching region)

Both use a configurable linear gap penalty scoring scheme.

This script is written for educational clarity with step-by-step comments
explaining every phase of each algorithm.

Author: Bioinformatics Portfolio Project
Date: 2026-02-27
"""

import os
from typing import Optional


# ---------------------------------------------------------------------------
# Scoring configuration
# ---------------------------------------------------------------------------

class ScoringScheme:
    """
    Holds the scoring parameters for alignment.

    Attributes:
        match:    Score added when two characters are identical (positive).
        mismatch: Score added when two characters differ (typically negative).
        gap:      Score added for introducing a gap / indel (negative).
    """

    def __init__(self, match: int = 2, mismatch: int = -1, gap: int = -2) -> None:
        self.match = match
        self.mismatch = mismatch
        self.gap = gap

    def score(self, a: str, b: str) -> int:
        """Return the match or mismatch score for two characters."""
        return self.match if a == b else self.mismatch

    def __repr__(self) -> str:
        return (f"ScoringScheme(match={self.match}, "
                f"mismatch={self.mismatch}, gap={self.gap})")


# ---------------------------------------------------------------------------
# Alignment result container
# ---------------------------------------------------------------------------

class AlignmentResult:
    """Stores the result of a pairwise alignment."""

    def __init__(
        self,
        algorithm: str,
        seq1_aligned: str,
        seq2_aligned: str,
        score: int,
        score_matrix: list[list[int]],
        seq1_name: str = "Seq1",
        seq2_name: str = "Seq2",
        seq1_original: str = "",
        seq2_original: str = "",
    ) -> None:
        self.algorithm = algorithm
        self.seq1_aligned = seq1_aligned
        self.seq2_aligned = seq2_aligned
        self.score = score
        self.score_matrix = score_matrix
        self.seq1_name = seq1_name
        self.seq2_name = seq2_name
        self.seq1_original = seq1_original
        self.seq2_original = seq2_original

    @property
    def alignment_length(self) -> int:
        return len(self.seq1_aligned)

    @property
    def matches(self) -> int:
        return sum(
            1 for a, b in zip(self.seq1_aligned, self.seq2_aligned)
            if a == b and a != "-"
        )

    @property
    def mismatches(self) -> int:
        return sum(
            1 for a, b in zip(self.seq1_aligned, self.seq2_aligned)
            if a != b and a != "-" and b != "-"
        )

    @property
    def gaps(self) -> int:
        return sum(
            1 for a, b in zip(self.seq1_aligned, self.seq2_aligned)
            if a == "-" or b == "-"
        )

    @property
    def identity_pct(self) -> float:
        length = self.alignment_length
        return 100.0 * self.matches / length if length > 0 else 0.0

    @property
    def gap_pct(self) -> float:
        length = self.alignment_length
        return 100.0 * self.gaps / length if length > 0 else 0.0

    def match_line(self) -> str:
        """
        Build the indicator line between aligned sequences:
          '|' for match, '.' for mismatch, ' ' for gap
        """
        indicators: list[str] = []
        for a, b in zip(self.seq1_aligned, self.seq2_aligned):
            if a == "-" or b == "-":
                indicators.append(" ")
            elif a == b:
                indicators.append("|")
            else:
                indicators.append(".")
        return "".join(indicators)


# ===================================================================
#  NEEDLEMAN-WUNSCH GLOBAL ALIGNMENT
# ===================================================================

def needleman_wunsch(
    seq1: str,
    seq2: str,
    scoring: ScoringScheme,
    seq1_name: str = "Seq1",
    seq2_name: str = "Seq2",
) -> AlignmentResult:
    """
    Perform Needleman-Wunsch global alignment of two sequences.

    Global alignment aligns the ENTIRE length of both sequences from
    end to end. It is best used when sequences are of similar length
    and are expected to be related along their full extent.

    ===== ALGORITHM OVERVIEW =====

    Given:
        seq1 of length m, seq2 of length n
        Scoring: match, mismatch, gap penalty

    The algorithm has three phases:
        1. INITIALIZATION  — Set up the (m+1) x (n+1) score matrix
        2. MATRIX FILLING  — Fill each cell using the recurrence relation
        3. TRACEBACK       — Follow pointers from bottom-right to top-left
    """
    m = len(seq1)  # Number of rows (seq1 along rows)
    n = len(seq2)  # Number of columns (seq2 along columns)

    # -----------------------------------------------------------------
    # PHASE 1: INITIALIZATION
    # -----------------------------------------------------------------
    # Create a score matrix F of size (m+1) x (n+1).
    # F[i][j] will hold the optimal alignment score of seq1[0..i-1]
    # aligned against seq2[0..j-1].
    #
    # For global alignment, the first row and column represent aligning
    # one sequence against all gaps:
    #   F[i][0] = i * gap_penalty   (seq1[0..i-1] vs all gaps)
    #   F[0][j] = j * gap_penalty   (all gaps vs seq2[0..j-1])
    # -----------------------------------------------------------------

    # Initialize the score matrix with zeros
    F: list[list[int]] = [[0] * (n + 1) for _ in range(m + 1)]

    # Initialize the traceback matrix to record which cell we came from.
    # Values: 'D' = diagonal, 'U' = up, 'L' = left, '0' = origin
    traceback: list[list[str]] = [["0"] * (n + 1) for _ in range(m + 1)]

    # Fill first column: aligning seq1[0..i-1] against i gaps
    for i in range(1, m + 1):
        F[i][0] = i * scoring.gap
        traceback[i][0] = "U"  # Came from cell above (Up)

    # Fill first row: aligning j gaps against seq2[0..j-1]
    for j in range(1, n + 1):
        F[0][j] = j * scoring.gap
        traceback[0][j] = "L"  # Came from cell to the left (Left)

    # -----------------------------------------------------------------
    # PHASE 2: MATRIX FILLING
    # -----------------------------------------------------------------
    # For each cell F[i][j], compute the score as the maximum of three
    # possible moves:
    #
    #   DIAGONAL: F[i-1][j-1] + score(seq1[i-1], seq2[j-1])
    #       -> Aligns seq1[i-1] with seq2[j-1] (match or mismatch)
    #
    #   UP:       F[i-1][j] + gap_penalty
    #       -> Aligns seq1[i-1] with a gap in seq2 (deletion in seq2)
    #
    #   LEFT:     F[i][j-1] + gap_penalty
    #       -> Aligns a gap in seq1 with seq2[j-1] (insertion in seq1)
    #
    # We take the MAXIMUM because we want the highest-scoring alignment.
    # -----------------------------------------------------------------

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Calculate the three possible scores for this cell
            diag_score = F[i - 1][j - 1] + scoring.score(seq1[i - 1], seq2[j - 1])
            up_score = F[i - 1][j] + scoring.gap
            left_score = F[i][j - 1] + scoring.gap

            # Pick the maximum score
            best_score = max(diag_score, up_score, left_score)
            F[i][j] = best_score

            # Record which direction gave the best score (for traceback)
            if best_score == diag_score:
                traceback[i][j] = "D"  # Diagonal
            elif best_score == up_score:
                traceback[i][j] = "U"  # Up
            else:
                traceback[i][j] = "L"  # Left

    # -----------------------------------------------------------------
    # PHASE 3: TRACEBACK
    # -----------------------------------------------------------------
    # Start at the bottom-right corner F[m][n] (since global alignment
    # must include all of both sequences) and follow the traceback
    # pointers back to F[0][0].
    #
    # At each cell:
    #   'D' (diagonal) -> both characters aligned: add seq1[i-1], seq2[j-1]
    #   'U' (up)       -> gap in seq2: add seq1[i-1], '-'
    #   'L' (left)     -> gap in seq1: add '-', seq2[j-1]
    #
    # We build the alignment strings in reverse, then flip them.
    # -----------------------------------------------------------------

    aligned1: list[str] = []
    aligned2: list[str] = []
    i, j = m, n

    while i > 0 or j > 0:
        if i > 0 and j > 0 and traceback[i][j] == "D":
            # Diagonal move: align seq1[i-1] with seq2[j-1]
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and traceback[i][j] == "U":
            # Up move: seq1[i-1] aligned with gap
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            # Left move: gap aligned with seq2[j-1]
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    # Reverse the aligned sequences (we built them backwards)
    aligned1.reverse()
    aligned2.reverse()

    # The final global alignment score is at F[m][n]
    final_score = F[m][n]

    return AlignmentResult(
        algorithm="Needleman-Wunsch (Global)",
        seq1_aligned="".join(aligned1),
        seq2_aligned="".join(aligned2),
        score=final_score,
        score_matrix=F,
        seq1_name=seq1_name,
        seq2_name=seq2_name,
        seq1_original=seq1,
        seq2_original=seq2,
    )


# ===================================================================
#  SMITH-WATERMAN LOCAL ALIGNMENT
# ===================================================================

def smith_waterman(
    seq1: str,
    seq2: str,
    scoring: ScoringScheme,
    seq1_name: str = "Seq1",
    seq2_name: str = "Seq2",
) -> AlignmentResult:
    """
    Perform Smith-Waterman local alignment of two sequences.

    Local alignment finds the highest-scoring matching SUBSEQUENCE
    between two sequences. It is best for finding conserved regions
    or domains within otherwise divergent sequences.

    ===== ALGORITHM OVERVIEW =====

    The Smith-Waterman algorithm is a modification of Needleman-Wunsch
    with three key differences:

      1. INITIALIZATION: First row and column are all ZEROS (not gap costs).
         This allows the alignment to start anywhere in either sequence.

      2. RECURRENCE: The score is floored at ZERO. If all three moves
         (diagonal, up, left) give a negative score, the cell gets 0.
         This prevents unfavorable regions from dragging down the score.

      3. TRACEBACK: Starts at the HIGHEST-SCORING cell (not bottom-right)
         and ends when we reach a cell with score 0 (not necessarily 0,0).
    """
    m = len(seq1)
    n = len(seq2)

    # -----------------------------------------------------------------
    # PHASE 1: INITIALIZATION
    # -----------------------------------------------------------------
    # For local alignment, the ENTIRE first row and column are 0.
    # This means: "starting an alignment at any position costs nothing."
    # No gap penalties accumulate along the edges.
    # -----------------------------------------------------------------

    F: list[list[int]] = [[0] * (n + 1) for _ in range(m + 1)]
    traceback: list[list[str]] = [["0"] * (n + 1) for _ in range(m + 1)]

    # First row and column are already 0 — no further initialization needed.
    # (This is the KEY DIFFERENCE from Needleman-Wunsch.)

    # Track the position and value of the maximum score in the matrix.
    # We will start traceback from this cell.
    max_score = 0
    max_i, max_j = 0, 0

    # -----------------------------------------------------------------
    # PHASE 2: MATRIX FILLING
    # -----------------------------------------------------------------
    # Same recurrence as Needleman-Wunsch, BUT with one crucial addition:
    # the score is floored at zero.
    #
    #   F[i][j] = max(
    #       0,                                               <-- FLOOR AT ZERO
    #       F[i-1][j-1] + score(seq1[i-1], seq2[j-1]),      <-- diagonal
    #       F[i-1][j] + gap_penalty,                         <-- up
    #       F[i][j-1] + gap_penalty                          <-- left
    #   )
    #
    # The zero floor means: "it is always at least as good to start a
    # new alignment here rather than extend a negative-scoring one."
    # -----------------------------------------------------------------

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Calculate the three possible scores
            diag_score = F[i - 1][j - 1] + scoring.score(seq1[i - 1], seq2[j - 1])
            up_score = F[i - 1][j] + scoring.gap
            left_score = F[i][j - 1] + scoring.gap

            # Take the maximum, but FLOOR IT AT ZERO
            best_score = max(0, diag_score, up_score, left_score)
            F[i][j] = best_score

            # Record traceback direction
            if best_score == 0:
                traceback[i][j] = "0"  # Alignment starts fresh here
            elif best_score == diag_score:
                traceback[i][j] = "D"
            elif best_score == up_score:
                traceback[i][j] = "U"
            else:
                traceback[i][j] = "L"

            # Update the global maximum for traceback start
            if best_score > max_score:
                max_score = best_score
                max_i, max_j = i, j

    # -----------------------------------------------------------------
    # PHASE 3: TRACEBACK
    # -----------------------------------------------------------------
    # KEY DIFFERENCE from Needleman-Wunsch:
    #   - START at the highest-scoring cell (max_i, max_j)
    #   - STOP when we reach a cell with score 0
    #
    # This extracts only the high-scoring local region, ignoring
    # poorly matching flanking regions.
    # -----------------------------------------------------------------

    aligned1: list[str] = []
    aligned2: list[str] = []
    i, j = max_i, max_j

    while i > 0 and j > 0 and F[i][j] > 0:
        if traceback[i][j] == "D":
            # Diagonal: align both characters
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif traceback[i][j] == "U":
            # Up: gap in seq2
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        elif traceback[i][j] == "L":
            # Left: gap in seq1
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        else:
            # Reached a 0 cell — stop
            break

    # Reverse (built backwards)
    aligned1.reverse()
    aligned2.reverse()

    return AlignmentResult(
        algorithm="Smith-Waterman (Local)",
        seq1_aligned="".join(aligned1),
        seq2_aligned="".join(aligned2),
        score=max_score,
        score_matrix=F,
        seq1_name=seq1_name,
        seq2_name=seq2_name,
        seq1_original=seq1,
        seq2_original=seq2,
    )


# ---------------------------------------------------------------------------
# FASTA parser
# ---------------------------------------------------------------------------

def read_fasta(filepath: str) -> list[tuple[str, str]]:
    """
    Read a multi-sequence FASTA file.

    Returns a list of (header, sequence) tuples.
    """
    sequences: list[tuple[str, str]] = []
    current_header = ""
    current_seq: list[str] = []

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                # Save previous sequence if exists
                if current_header:
                    sequences.append((current_header, "".join(current_seq)))
                current_header = line[1:].strip()
                current_seq = []
            elif line:
                current_seq.append(line.upper())

    # Don't forget the last sequence
    if current_header:
        sequences.append((current_header, "".join(current_seq)))

    return sequences


# ---------------------------------------------------------------------------
# Matrix display
# ---------------------------------------------------------------------------

def format_matrix(
    matrix: list[list[int]],
    seq1: str,
    seq2: str,
    max_display: int = 20,
) -> str:
    """
    Format the scoring matrix as a readable string.

    For large sequences, only displays the first max_display x max_display
    portion to keep output manageable.
    """
    m = min(len(seq1) + 1, max_display + 1)
    n = min(len(seq2) + 1, max_display + 1)

    truncated = len(seq1) + 1 > max_display + 1 or len(seq2) + 1 > max_display + 1

    lines: list[str] = []

    # Header row: gap + seq2 characters
    header = "       "  # spacing for row labels
    header += "  -  "
    for j in range(1, n):
        header += f"  {seq2[j - 1]}  "
    if truncated:
        header += " ..."
    lines.append(header)

    # Separator
    lines.append("     " + "-" * (5 * n + 2))

    # Matrix rows
    for i in range(m):
        row_label = " - |" if i == 0 else f" {seq1[i - 1]} |"
        row_str = f"  {row_label}"
        for j in range(n):
            row_str += f"{matrix[i][j]:>4} "
        if truncated:
            row_str += " ..."
        lines.append(row_str)

    if truncated:
        lines.append("     ..." + "     " * min(5, n))
        lines.append(f"  (Matrix truncated. Full size: "
                     f"{len(seq1) + 1} x {len(seq2) + 1})")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Alignment display
# ---------------------------------------------------------------------------

def format_alignment(result: AlignmentResult, line_width: int = 60) -> str:
    """Format the alignment for display with match indicators."""
    lines: list[str] = []

    seq1 = result.seq1_aligned
    seq2 = result.seq2_aligned
    match_indicators = result.match_line()

    name1 = result.seq1_name[:12].ljust(12)
    name2 = result.seq2_name[:12].ljust(12)
    spacer = " " * 12

    for start in range(0, len(seq1), line_width):
        end = min(start + line_width, len(seq1))
        lines.append(f"  {name1}  {seq1[start:end]}")
        lines.append(f"  {spacer}  {match_indicators[start:end]}")
        lines.append(f"  {name2}  {seq2[start:end]}")
        lines.append("")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Statistics display
# ---------------------------------------------------------------------------

def format_statistics(result: AlignmentResult) -> str:
    """Format alignment statistics."""
    lines: list[str] = []
    lines.append(f"  Algorithm        : {result.algorithm}")
    lines.append(f"  Alignment score  : {result.score}")
    lines.append(f"  Alignment length : {result.alignment_length}")
    lines.append(f"  Matches          : {result.matches}")
    lines.append(f"  Mismatches       : {result.mismatches}")
    lines.append(f"  Gaps             : {result.gaps}")
    lines.append(f"  Identity         : {result.identity_pct:.1f}%")
    lines.append(f"  Gap percentage   : {result.gap_pct:.1f}%")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Full report for one alignment
# ---------------------------------------------------------------------------

def format_single_report(result: AlignmentResult,
                         show_matrix: bool = True) -> str:
    """Generate a full report section for one alignment result."""
    lines: list[str] = []

    lines.append(f"\n{'=' * 60}")
    lines.append(f"  {result.algorithm}")
    lines.append(f"{'=' * 60}")

    lines.append(f"\n  Sequences:")
    lines.append(f"    {result.seq1_name}: {result.seq1_original}")
    lines.append(f"    {result.seq2_name}: {result.seq2_original}")

    if show_matrix:
        lines.append(f"\n  Scoring Matrix:")
        lines.append(format_matrix(
            result.score_matrix,
            result.seq1_original,
            result.seq2_original,
        ))

    lines.append(f"\n  Alignment:")
    lines.append(format_alignment(result))

    lines.append(f"  Statistics:")
    lines.append(format_statistics(result))

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Comparison report
# ---------------------------------------------------------------------------

def format_comparison(global_result: AlignmentResult,
                      local_result: AlignmentResult) -> str:
    """Generate a side-by-side comparison of global vs local alignment."""
    lines: list[str] = []

    lines.append(f"\n{'=' * 60}")
    lines.append(f"  COMPARISON: Global vs Local Alignment")
    lines.append(f"{'=' * 60}")

    lines.append(f"\n  {'Metric':<20} {'Global':>12} {'Local':>12}")
    lines.append(f"  {'-' * 20} {'-' * 12} {'-' * 12}")

    lines.append(f"  {'Score':<20} {global_result.score:>12} "
                 f"{local_result.score:>12}")
    lines.append(f"  {'Alignment length':<20} {global_result.alignment_length:>12} "
                 f"{local_result.alignment_length:>12}")
    lines.append(f"  {'Matches':<20} {global_result.matches:>12} "
                 f"{local_result.matches:>12}")
    lines.append(f"  {'Mismatches':<20} {global_result.mismatches:>12} "
                 f"{local_result.mismatches:>12}")
    lines.append(f"  {'Gaps':<20} {global_result.gaps:>12} "
                 f"{local_result.gaps:>12}")
    lines.append(f"  {'Identity %':<20} {global_result.identity_pct:>11.1f}% "
                 f"{local_result.identity_pct:>11.1f}%")
    lines.append(f"  {'Gap %':<20} {global_result.gap_pct:>11.1f}% "
                 f"{local_result.gap_pct:>11.1f}%")

    # Interpretation
    lines.append(f"\n  Interpretation:")
    if global_result.identity_pct > 80:
        lines.append(
            "    - High global identity suggests the sequences are closely related"
            "\n      across their entire length (likely orthologs)."
        )
    elif global_result.identity_pct > 50:
        lines.append(
            "    - Moderate global identity suggests evolutionary relationship"
            "\n      with some divergence."
        )
    else:
        lines.append(
            "    - Low global identity; sequences may share only local regions"
            "\n      of similarity."
        )

    if local_result.score > global_result.score:
        lines.append(
            "    - Local score > global score: the best matching region is"
            "\n      penalized by poor flanking regions in global alignment."
        )
    elif local_result.alignment_length < global_result.alignment_length:
        lines.append(
            "    - Local alignment is shorter, focusing on the conserved core."
        )

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Run pairwise alignments on sample sequences and generate reports."""
    # Resolve paths relative to this script's location
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    fasta_path = os.path.join(project_dir, "data", "sequences.fasta")
    output_path = os.path.join(project_dir, "output", "alignment_report.txt")

    # Ensure output directory exists
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    print("Pairwise Sequence Alignment Tool")
    print("=" * 50)

    # Read sequences
    print(f"\nReading sequences from: {fasta_path}")
    sequences = read_fasta(fasta_path)
    print(f"Loaded {len(sequences)} sequences:\n")
    for header, seq in sequences:
        display_seq = seq if len(seq) <= 40 else seq[:37] + "..."
        print(f"  {header[:50]}")
        print(f"    Length: {len(seq)}, Sequence: {display_seq}\n")

    # Define scoring scheme
    scoring = ScoringScheme(match=2, mismatch=-1, gap=-2)
    print(f"Scoring: {scoring}\n")

    # We will align three pairs:
    #   Pair 1: Hemoglobin alpha (Human vs Gorilla) — very similar
    #   Pair 2: Insulin B-chain (Human vs Mouse) — moderately similar
    #   Pair 3: Short demo sequences — shows full matrix

    pairs: list[tuple[int, int]] = [(0, 1), (2, 3), (4, 5)]
    full_report_parts: list[str] = []

    full_report_parts.append("*" * 70)
    full_report_parts.append("    PAIRWISE SEQUENCE ALIGNMENT — FULL REPORT")
    full_report_parts.append("*" * 70)
    full_report_parts.append(f"\nScoring scheme: {scoring}")

    for pair_idx, (idx1, idx2) in enumerate(pairs, 1):
        if idx1 >= len(sequences) or idx2 >= len(sequences):
            continue

        name1, seq1 = sequences[idx1]
        name2, seq2 = sequences[idx2]

        # Use short names for display
        short_name1 = name1.split("_")[0] if "_" in name1 else name1[:20]
        short_name2 = name2.split("_")[0] if "_" in name2 else name2[:20]

        print(f"\n{'=' * 50}")
        print(f"Pair {pair_idx}: {short_name1} vs {short_name2}")
        print(f"{'=' * 50}")

        full_report_parts.append(f"\n\n{'#' * 70}")
        full_report_parts.append(f"  PAIR {pair_idx}: {name1} vs {name2}")
        full_report_parts.append(f"{'#' * 70}")

        # --- Needleman-Wunsch (Global) ---
        print("\n  Running Needleman-Wunsch (global)...")
        global_result = needleman_wunsch(
            seq1, seq2, scoring,
            seq1_name=short_name1, seq2_name=short_name2,
        )
        print(f"    Score: {global_result.score}")
        print(f"    Identity: {global_result.identity_pct:.1f}%")
        print(f"    Gaps: {global_result.gaps}")

        # Show matrix only for short sequences
        show_matrix = len(seq1) <= 15 and len(seq2) <= 15

        full_report_parts.append(
            format_single_report(global_result, show_matrix=show_matrix)
        )

        # --- Smith-Waterman (Local) ---
        print("\n  Running Smith-Waterman (local)...")
        local_result = smith_waterman(
            seq1, seq2, scoring,
            seq1_name=short_name1, seq2_name=short_name2,
        )
        print(f"    Score: {local_result.score}")
        print(f"    Identity: {local_result.identity_pct:.1f}%")
        print(f"    Alignment length: {local_result.alignment_length}")

        full_report_parts.append(
            format_single_report(local_result, show_matrix=show_matrix)
        )

        # --- Comparison ---
        full_report_parts.append(format_comparison(global_result, local_result))

    # Footer
    full_report_parts.append(f"\n\n{'*' * 70}")
    full_report_parts.append("  End of Report")
    full_report_parts.append(f"{'*' * 70}")

    # Combine and save
    full_report = "\n".join(full_report_parts)

    with open(output_path, "w") as fh:
        fh.write(full_report)

    print(f"\n{'=' * 50}")
    print(f"Full report saved to: {output_path}")
    print(f"{'=' * 50}")
    print("\nFull report preview:\n")
    print(full_report)


if __name__ == "__main__":
    main()
