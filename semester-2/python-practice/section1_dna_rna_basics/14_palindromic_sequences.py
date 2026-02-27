"""
Problem 14: Detect Palindromic Sequences in DNA
==================================================
Find all palindromic sequences (restriction enzyme recognition sites)
in a DNA string.

Concept:
    A DNA palindrome is NOT the same as a text palindrome.
    A DNA sequence is palindromic if it equals its own reverse complement.

    Example:
      5'-GAATTC-3'    (EcoRI recognition site)
      3'-CTTAAG-5'

    Reading the top strand 5'->3' gives GAATTC.
    Reading the bottom strand 5'->3' gives GAATTC (same!).

    These are important because restriction enzymes recognize and cut
    at palindromic sites. Most recognition sites are 4-8 bp long.
"""

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def reverse_complement(dna: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return "".join(COMPLEMENT[b] for b in reversed(dna.upper()))


def is_palindrome(dna: str) -> bool:
    """Check if a DNA sequence is a palindrome (equals its reverse complement).

    Args:
        dna: A DNA sequence string.

    Returns:
        True if the sequence equals its reverse complement.
    """
    dna = dna.upper()
    return dna == reverse_complement(dna)


def find_palindromes(dna: str, min_len: int = 4, max_len: int = 12) -> list[dict]:
    """Find all palindromic subsequences in a DNA sequence.

    Args:
        dna: A DNA sequence string.
        min_len: Minimum palindrome length (must be even; default 4).
        max_len: Maximum palindrome length (default 12).

    Returns:
        List of dicts with 'position', 'length', 'sequence' for each palindrome.
    """
    dna = dna.upper()
    palindromes = []

    for length in range(min_len, max_len + 1, 2):  # Only even lengths
        for i in range(len(dna) - length + 1):
            subseq = dna[i:i + length]
            if is_palindrome(subseq):
                palindromes.append({
                    "position": i,
                    "length": length,
                    "sequence": subseq,
                })

    palindromes.sort(key=lambda x: (x["position"], x["length"]))
    return palindromes


if __name__ == "__main__":
    # Quick palindrome checks
    print("--- Palindrome checks ---")
    test_seqs = ["GAATTC", "AAGCTT", "ATGCAT", "ATGCCC"]
    for seq in test_seqs:
        rc = reverse_complement(seq)
        result = is_palindrome(seq)
        print(f"  {seq} -> rev_comp={rc} -> {'PALINDROME' if result else 'not palindrome'}")
    print()

    # Find palindromes in a longer sequence
    dna = "TCAATGCATGCGGGTCTATATGCATCGATCGATCGATCGATCGATCGATCGATCGAATTC"
    print(f"--- Finding palindromes in sequence ---")
    print(f"Sequence: {dna}")
    print(f"Length:   {len(dna)} bp")
    print()

    palindromes = find_palindromes(dna, min_len=4, max_len=8)
    print(f"Found {len(palindromes)} palindromic subsequences (length 4-8):")
    for p in palindromes:
        print(f"  Position {p['position']:>3}, Length {p['length']}: {p['sequence']}")

    # Known restriction enzyme sites
    print()
    print("--- Common restriction enzyme palindromes ---")
    enzymes = {
        "EcoRI": "GAATTC",
        "BamHI": "GGATCC",
        "HindIII": "AAGCTT",
        "NdeI": "CATATG",
    }
    for name, site in enzymes.items():
        print(f"  {name:>8}: {site}  palindrome={is_palindrome(site)}")
