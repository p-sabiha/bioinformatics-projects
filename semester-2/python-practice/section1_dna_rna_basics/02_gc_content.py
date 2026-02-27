"""
Problem 2: Calculate GC Content Percentage
============================================
Given a DNA string, calculate the percentage of bases that are G or C.

Concept:
    GC content is a key property of DNA sequences. It affects:
    - Melting temperature (higher GC = higher Tm)
    - Gene density (GC-rich regions tend to have more genes)
    - Structural stability (G-C pairs have 3 hydrogen bonds vs 2 for A-T)
    Typical GC content ranges from ~25% to ~75% across organisms.
"""


def gc_content(dna: str) -> float:
    """Calculate the GC content of a DNA sequence as a percentage.

    Args:
        dna: A string representing a DNA sequence.

    Returns:
        GC content as a percentage (0.0 to 100.0).
        Returns 0.0 for an empty sequence.
    """
    dna = dna.upper()
    if len(dna) == 0:
        return 0.0

    gc_count = dna.count("G") + dna.count("C")
    return (gc_count / len(dna)) * 100


if __name__ == "__main__":
    sequences = {
        "High GC": "GCGCGCGCGCATGCGCGCGC",
        "Low GC":  "AATATATAATATAATATAAT",
        "Balanced": "ATGCATGCATGCATGC",
        "E. coli sample": "AGCTTTTCATTCTGACTGCA",
    }

    for label, seq in sequences.items():
        pct = gc_content(seq)
        print(f"{label}: {seq}")
        print(f"  GC Content: {pct:.2f}%")
        print()
