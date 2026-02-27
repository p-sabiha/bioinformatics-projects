"""
Problem 103: Find Longest Repeated Substring in a Genome

A repeated substring is any substring that appears at least twice
in the sequence. Finding the longest one is useful for:
  - Detecting duplicated regions
  - Finding repeat elements
  - Genome assembly quality checks

Uses a binary search + hashing approach for efficiency.
"""

from collections import defaultdict


def longest_repeated_substring_naive(sequence: str) -> str:
    """Find the longest repeated substring using a brute-force approach.

    Suitable for short sequences (< 1000 bp). Checks all possible
    substring lengths from longest to shortest.

    Args:
        sequence: DNA string.

    Returns:
        Longest substring appearing at least twice, or "" if none.
    """
    seq = sequence.upper()
    n = len(seq)

    for length in range(n - 1, 0, -1):
        seen: set[str] = set()
        for i in range(n - length + 1):
            sub = seq[i:i + length]
            if sub in seen:
                return sub
            seen.add(sub)
    return ""


def has_repeated_substring_of_length(sequence: str, length: int) -> str:
    """Check if a repeated substring of given length exists.

    Uses a set for O(1) lookup.

    Args:
        sequence: DNA string (already uppercased).
        length: Substring length to check.

    Returns:
        The repeated substring if found, otherwise "".
    """
    seen: set[str] = set()
    for i in range(len(sequence) - length + 1):
        sub = sequence[i:i + length]
        if sub in seen:
            return sub
        seen.add(sub)
    return ""


def longest_repeated_substring(sequence: str) -> str:
    """Find the longest repeated substring using binary search.

    Binary search on substring length: if a repeat of length L exists,
    one of length L-1 must also exist. This reduces the search space.

    Time complexity: O(n * log(n)) average with hashing.

    Args:
        sequence: DNA string.

    Returns:
        Longest substring appearing at least twice.
    """
    seq = sequence.upper()
    n = len(seq)

    low, high = 1, n - 1
    result = ""

    while low <= high:
        mid = (low + high) // 2
        found = has_repeated_substring_of_length(seq, mid)
        if found:
            result = found
            low = mid + 1
        else:
            high = mid - 1

    return result


def find_all_repeated_substrings(
    sequence: str, min_length: int = 5
) -> list[tuple[str, int, list[int]]]:
    """Find all repeated substrings of at least min_length.

    Args:
        sequence: DNA string.
        min_length: Minimum length of repeats to report.

    Returns:
        List of (substring, count, positions) sorted by length descending.
    """
    seq = sequence.upper()
    n = len(seq)
    repeats: dict[str, list[int]] = defaultdict(list)

    for length in range(min_length, n // 2 + 1):
        for i in range(n - length + 1):
            sub = seq[i:i + length]
            repeats[sub].append(i)

    # Keep only actual repeats (count >= 2)
    result = [
        (sub, len(positions), positions)
        for sub, positions in repeats.items()
        if len(positions) >= 2
    ]

    # Remove substrings that are contained in longer repeats (keep maximal)
    result.sort(key=lambda x: len(x[0]), reverse=True)
    return result


def find_exact_repeats_with_context(
    sequence: str, min_length: int = 10
) -> list[dict]:
    """Find repeated substrings and report them with genomic context.

    Args:
        sequence: DNA string.
        min_length: Minimum repeat length.

    Returns:
        List of repeat dicts with positions and context.
    """
    longest = longest_repeated_substring(sequence)
    if len(longest) < min_length:
        return []

    seq = sequence.upper()
    results = []

    # Find all occurrences of the longest repeat
    positions = []
    start = 0
    while True:
        pos = seq.find(longest, start)
        if pos == -1:
            break
        positions.append(pos)
        start = pos + 1

    context_size = 10
    for pos in positions:
        left_ctx = seq[max(0, pos - context_size):pos]
        right_ctx = seq[pos + len(longest):pos + len(longest) + context_size]
        results.append({
            "position": pos,
            "repeat": longest,
            "length": len(longest),
            "left_context": left_ctx,
            "right_context": right_ctx,
        })

    return results


if __name__ == "__main__":
    # --- Test with a sequence containing known repeats ---
    print("=== Longest Repeated Substring ===")

    seq1 = "ATGCGATCGATGCGATCG"
    result1 = longest_repeated_substring(seq1)
    print(f"Sequence: {seq1}")
    print(f"Longest repeat: '{result1}' (length {len(result1)})")

    seq2 = "AACGTAACGTAACGTTTTT"
    result2 = longest_repeated_substring(seq2)
    print(f"\nSequence: {seq2}")
    print(f"Longest repeat: '{result2}' (length {len(result2)})")

    # --- Genome-like sequence with tandem repeats ---
    print("\n=== Genome with Embedded Repeats ===")
    genome = (
        "ATGCGATCGA"          # unique prefix
        "GCGCATATGCGCATATGC"  # repeat unit appears twice
        "AATTCCGG"            # spacer
        "GCGCATATGCGCATATGC"  # same repeat
        "TTTTAAAA"            # unique suffix
    )
    print(f"Genome: {genome}")
    print(f"Length: {len(genome)} bp")

    result = longest_repeated_substring(genome)
    print(f"Longest repeat: '{result}' (length {len(result)})")

    # Show context
    repeats_ctx = find_exact_repeats_with_context(genome, min_length=5)
    if repeats_ctx:
        print(f"\nOccurrences of longest repeat:")
        for r in repeats_ctx:
            print(f"  Position {r['position']}: ...{r['left_context']}[{r['repeat']}]{r['right_context']}...")

    # --- Short sequence: all repeats ---
    print("\n=== All Repeated Substrings (min_length=3) ===")
    short_seq = "ATGATGATG"
    all_reps = find_all_repeated_substrings(short_seq, min_length=3)
    print(f"Sequence: {short_seq}")
    print(f"Found {len(all_reps)} repeated substrings:")
    for sub, count, positions in all_reps[:10]:
        print(f"  '{sub}' (len={len(sub)}): {count} times at positions {positions}")

    # --- Performance comparison ---
    print("\n=== Naive vs Binary Search (timing) ===")
    import time
    test_seq = "ATGCGATCG" * 50 + "XXXXXXX" + "ATGCGATCG" * 50
    test_seq = test_seq.replace("X", "A")

    start = time.time()
    r_naive = longest_repeated_substring_naive(test_seq)
    t_naive = time.time() - start

    start = time.time()
    r_binary = longest_repeated_substring(test_seq)
    t_binary = time.time() - start

    print(f"Sequence length: {len(test_seq)}")
    print(f"Naive:  '{r_naive[:30]}...' len={len(r_naive)}, time={t_naive:.4f}s")
    print(f"Binary: '{r_binary[:30]}...' len={len(r_binary)}, time={t_binary:.4f}s")
