"""
Problem 5: Validate a DNA Sequence
====================================
Check whether a given string is a valid DNA sequence (contains only A, T, G, C).

Concept:
    Before processing a sequence, you should validate it.
    Valid DNA contains only the characters A, T, G, C (case-insensitive).
    Invalid characters could indicate:
    - Data corruption
    - Mixed DNA/RNA input (U instead of T)
    - IUPAC ambiguity codes (N, R, Y, etc.)
    - Non-biological text
"""


def validate_dna(sequence: str) -> bool:
    """Check if a string is a valid DNA sequence.

    Args:
        sequence: The string to validate.

    Returns:
        True if the sequence contains only A, T, G, C (case-insensitive).
        Returns False for empty strings.
    """
    if not sequence:
        return False
    valid_bases = set("ATGCatgc")
    return all(base in valid_bases for base in sequence)


def find_invalid_positions(sequence: str) -> list[tuple[int, str]]:
    """Find positions and characters that are not valid DNA bases.

    Args:
        sequence: The string to check.

    Returns:
        List of (position, character) tuples for invalid characters.
    """
    valid_bases = set("ATGCatgc")
    return [(i, ch) for i, ch in enumerate(sequence) if ch not in valid_bases]


if __name__ == "__main__":
    test_sequences = [
        ("ATGCGATCGA", "Pure DNA"),
        ("AUGCGAUCGA", "RNA (contains U)"),
        ("ATGCXYZATG", "Contains invalid chars"),
        ("atgcgatcga", "Lowercase DNA"),
        ("ATG CGATCGA", "Contains space"),
        ("", "Empty string"),
        ("ATGNNATGC", "Contains ambiguity code N"),
    ]

    for seq, label in test_sequences:
        is_valid = validate_dna(seq)
        print(f"[{'VALID' if is_valid else 'INVALID'}] {label}: '{seq}'")

        if not is_valid and seq:
            bad_positions = find_invalid_positions(seq)
            for pos, ch in bad_positions:
                print(f"    Invalid character '{ch}' at position {pos}")
        print()
