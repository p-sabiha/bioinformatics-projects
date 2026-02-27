"""
Problem 6: Transcribe DNA to RNA
==================================
Convert a DNA sequence to its RNA equivalent by replacing T with U.

Concept:
    Transcription is the process of copying DNA into messenger RNA (mRNA).
    In this process:
    - A remains A
    - T becomes U (Uracil replaces Thymine)
    - G remains G
    - C remains C

    The mRNA sequence matches the coding (sense) strand of DNA,
    except T is replaced by U. In reality, RNA polymerase reads the
    template (antisense) strand 3'→5', producing mRNA in the 5'→3' direction.

    For simplicity, we just replace T→U in the coding strand.
"""


def transcribe(dna: str) -> str:
    """Transcribe a DNA sequence to RNA by replacing T with U.

    Args:
        dna: A DNA sequence string.

    Returns:
        The corresponding RNA sequence.
    """
    return dna.upper().replace("T", "U")


def reverse_transcribe(rna: str) -> str:
    """Convert an RNA sequence back to DNA by replacing U with T.

    Args:
        rna: An RNA sequence string.

    Returns:
        The corresponding DNA sequence.
    """
    return rna.upper().replace("U", "T")


if __name__ == "__main__":
    dna_sequences = [
        "ATGCGATCGATCGA",
        "TTTTTTTT",
        "GATTACA",
    ]

    for dna in dna_sequences:
        rna = transcribe(dna)
        back_to_dna = reverse_transcribe(rna)
        print(f"DNA: {dna}")
        print(f"RNA: {rna}")
        print(f"Back to DNA: {back_to_dna}")
        assert back_to_dna == dna.upper(), "Round-trip failed!"
        print(f"  (round-trip verified)")
        print()
