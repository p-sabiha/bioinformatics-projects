"""
Problem 3: Reverse a DNA Sequence
===================================
Given a DNA string, return the reversed sequence.

Concept:
    DNA is read in a specific direction: 5' → 3'.
    The complementary strand runs 3' → 5'.
    Reversing a sequence is a building block for finding the reverse complement,
    which is essential for understanding double-stranded DNA.

    Note: Reversing alone is NOT the same as the reverse complement.
    This is just the first step.
"""


def reverse_sequence(dna: str) -> str:
    """Reverse a DNA sequence.

    Args:
        dna: A string representing a DNA sequence.

    Returns:
        The reversed DNA string.
    """
    return dna[::-1]


if __name__ == "__main__":
    sequences = [
        "ATGCGATCGA",
        "AAACCC",
        "GATTACA",
    ]

    for seq in sequences:
        rev = reverse_sequence(seq)
        print(f"Original:  5'-{seq}-3'")
        print(f"Reversed:  5'-{rev}-3'")
        # Verify lengths match
        assert len(seq) == len(rev), "Length mismatch!"
        print()
