"""
Problem 22: Edit Distance (Levenshtein Distance) Using Dynamic Programming

The edit distance (Levenshtein distance) between two strings is the minimum
number of single-character edits (insertions, deletions, or substitutions)
required to transform one string into the other.

In bioinformatics, this concept is fundamental to sequence alignment because:
    - Insertions correspond to gaps in the reference sequence.
    - Deletions correspond to gaps in the query sequence.
    - Substitutions correspond to point mutations.

Dynamic Programming approach:
    We build an (m+1) x (n+1) matrix where:
        - dp[i][j] = edit distance between seq1[:i] and seq2[:j]
    Base cases:
        - dp[0][j] = j  (inserting j characters)
        - dp[i][0] = i  (deleting i characters)
    Recurrence:
        - If seq1[i-1] == seq2[j-1]: dp[i][j] = dp[i-1][j-1]  (no cost)
        - Else: dp[i][j] = 1 + min(dp[i-1][j],     # deletion
                                     dp[i][j-1],     # insertion
                                     dp[i-1][j-1])   # substitution
"""


def edit_distance(seq1: str, seq2: str) -> int:
    """
    Compute the Levenshtein edit distance between two sequences.

    Args:
        seq1: First sequence.
        seq2: Second sequence.

    Returns:
        Minimum number of insertions, deletions, or substitutions needed.
    """
    m, n = len(seq1), len(seq2)

    # Create DP table of size (m+1) x (n+1)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    # Base cases: transforming to/from empty string
    for i in range(m + 1):
        dp[i][0] = i  # delete all characters from seq1[:i]
    for j in range(n + 1):
        dp[0][j] = j  # insert all characters of seq2[:j]

    # Fill the DP table
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                # Characters match -> no additional cost
                dp[i][j] = dp[i - 1][j - 1]
            else:
                # Take the minimum of three operations + 1
                dp[i][j] = 1 + min(
                    dp[i - 1][j],      # deletion from seq1
                    dp[i][j - 1],      # insertion into seq1
                    dp[i - 1][j - 1]   # substitution
                )

    return dp[m][n]


def edit_distance_with_traceback(seq1: str, seq2: str) -> tuple[int, list[str]]:
    """
    Compute edit distance and return the sequence of operations.

    Args:
        seq1: First sequence.
        seq2: Second sequence.

    Returns:
        Tuple of (distance, list of operation strings).
    """
    m, n = len(seq1), len(seq2)

    dp = [[0] * (n + 1) for _ in range(m + 1)]
    # Track which operation was used at each cell
    ops = [[""] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i
        if i > 0:
            ops[i][0] = "delete"
    for j in range(n + 1):
        dp[0][j] = j
        if j > 0:
            ops[0][j] = "insert"

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                dp[i][j] = dp[i - 1][j - 1]
                ops[i][j] = "match"
            else:
                deletion = dp[i - 1][j]
                insertion = dp[i][j - 1]
                substitution = dp[i - 1][j - 1]
                best = min(deletion, insertion, substitution)
                dp[i][j] = best + 1

                if best == substitution:
                    ops[i][j] = "substitute"
                elif best == deletion:
                    ops[i][j] = "delete"
                else:
                    ops[i][j] = "insert"

    # Traceback to reconstruct operations
    operations = []
    i, j = m, n
    while i > 0 or j > 0:
        op = ops[i][j]
        if op == "match":
            operations.append(f"Match: {seq1[i-1]} == {seq2[j-1]}")
            i -= 1
            j -= 1
        elif op == "substitute":
            operations.append(f"Substitute: {seq1[i-1]} -> {seq2[j-1]}")
            i -= 1
            j -= 1
        elif op == "delete":
            operations.append(f"Delete: {seq1[i-1]} from seq1")
            i -= 1
        elif op == "insert":
            operations.append(f"Insert: {seq2[j-1]} into seq1")
            j -= 1

    operations.reverse()
    return dp[m][n], operations


def print_dp_matrix(seq1: str, seq2: str) -> None:
    """Print the full DP matrix for visualization."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                dp[i][j] = dp[i - 1][j - 1]
            else:
                dp[i][j] = 1 + min(dp[i - 1][j], dp[i][j - 1], dp[i - 1][j - 1])

    # Header row
    header = "      " + "  ".join(f"{c:>2}" for c in seq2)
    print(f"       -  {header.strip()}")
    for i in range(m + 1):
        label = seq1[i - 1] if i > 0 else "-"
        row_str = "  ".join(f"{dp[i][j]:>2}" for j in range(n + 1))
        print(f"  {label:>2}  {row_str}")


if __name__ == "__main__":
    # --- Example 1: DNA sequences ---
    seq1 = "AGTCG"
    seq2 = "AGCCG"

    print("=" * 55)
    print("Edit Distance (Levenshtein) Calculator")
    print("=" * 55)
    print(f"Sequence 1: {seq1}")
    print(f"Sequence 2: {seq2}")
    print(f"\nEdit distance: {edit_distance(seq1, seq2)}")

    print("\nDP Matrix:")
    print_dp_matrix(seq1, seq2)

    dist, operations = edit_distance_with_traceback(seq1, seq2)
    print(f"\nOperations to transform '{seq1}' -> '{seq2}':")
    for op in operations:
        print(f"  {op}")

    # --- Example 2: Different-length sequences ---
    print("\n" + "=" * 55)
    seq3 = "GATTACA"
    seq4 = "GATCA"

    print(f"Sequence 1: {seq3}")
    print(f"Sequence 2: {seq4}")
    print(f"Edit distance: {edit_distance(seq3, seq4)}")

    dist2, ops2 = edit_distance_with_traceback(seq3, seq4)
    print(f"\nOperations to transform '{seq3}' -> '{seq4}':")
    for op in ops2:
        print(f"  {op}")

    # --- Example 3: Completely different ---
    print("\n" + "=" * 55)
    seq5 = "AAAA"
    seq6 = "TTTT"
    print(f"Sequence 1: {seq5}")
    print(f"Sequence 2: {seq6}")
    print(f"Edit distance: {edit_distance(seq5, seq6)} (all substitutions)")
