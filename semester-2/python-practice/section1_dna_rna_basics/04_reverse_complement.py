"""
Problem 4: Find the Reverse Complement of a DNA Sequence
==========================================================
Given a DNA string, return its reverse complement.

Concept:
    DNA is double-stranded. The two strands are antiparallel and complementary:
      A pairs with T
      T pairs with A
      G pairs with C
      C pairs with G

    The reverse complement is found by:
      1. Complementing each base (A↔T, G↔C)
      2. Reversing the resulting string

    This gives you the sequence of the opposite strand read 5'→3'.

    Example:
      5'-ATGC-3'  (given strand)
      3'-TACG-5'  (complement)
      5'-GCAT-3'  (reverse complement — what you'd actually sequence)
"""


# Complement lookup table
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def complement(dna: str) -> str:
    """Return the complement of a DNA sequence (without reversing)."""
    dna = dna.upper()
    return "".join(COMPLEMENT[base] for base in dna)


def reverse_complement(dna: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        dna: A string representing a DNA sequence (A, T, G, C only).

    Returns:
        The reverse complement string.
    """
    return complement(dna)[::-1]


if __name__ == "__main__":
    sequences = [
        "ATGC",
        "AAAACCCGGT",
        "GATTACA",
    ]

    for seq in sequences:
        comp = complement(seq)
        rev_comp = reverse_complement(seq)
        print(f"Original:            5'-{seq}-3'")
        print(f"Complement:          3'-{comp}-5'")
        print(f"Reverse Complement:  5'-{rev_comp}-3'")
        # Double reverse complement should give back the original
        assert reverse_complement(rev_comp) == seq.upper(), "Double rev-comp failed!"
        print(f"  (verified: rev_comp of rev_comp == original)")
        print()
