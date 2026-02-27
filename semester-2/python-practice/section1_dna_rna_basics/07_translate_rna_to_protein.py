"""
Problem 7: Translate RNA to Protein
=====================================
Translate an RNA sequence into a protein (amino acid) sequence using the
standard genetic code (codon table).

Concept:
    Translation converts mRNA into protein at the ribosome.
    - Each codon (3 RNA bases) codes for one amino acid.
    - Translation starts at AUG (Methionine / start codon).
    - Translation stops at UAA, UAG, or UGA (stop codons).
    - There are 64 possible codons coding for 20 amino acids + stop.

    The standard genetic code is (nearly) universal across all life.
"""

# Standard genetic code: RNA codon -> single-letter amino acid
CODON_TABLE: dict[str, str] = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_rna(rna: str) -> str:
    """Translate an RNA sequence into a protein sequence.

    Reads from the first AUG codon and stops at the first stop codon.
    If no AUG is found, translates from the beginning.
    '*' represents a stop codon in the output.

    Args:
        rna: An RNA sequence string (must be uppercase, A/U/G/C).

    Returns:
        A protein string using single-letter amino acid codes.
    """
    rna = rna.upper()
    protein = []

    # Find the first AUG start codon
    start = rna.find("AUG")
    if start == -1:
        start = 0  # No start codon found; translate from beginning

    # Read codons from start position
    for i in range(start, len(rna) - 2, 3):
        codon = rna[i:i + 3]
        if len(codon) < 3:
            break
        amino_acid = CODON_TABLE.get(codon, "?")
        if amino_acid == "*":
            break  # Stop codon reached
        protein.append(amino_acid)

    return "".join(protein)


def translate_all_codons(rna: str) -> str:
    """Translate every codon in an RNA sequence (no start/stop logic).

    Useful for seeing the full translation without stopping.
    """
    rna = rna.upper()
    protein = []
    for i in range(0, len(rna) - 2, 3):
        codon = rna[i:i + 3]
        amino_acid = CODON_TABLE.get(codon, "?")
        protein.append(amino_acid)
    return "".join(protein)


if __name__ == "__main__":
    # Example: a short mRNA with start and stop codons
    rna_sequences = [
        ("AUGGCCAUGGCGCCCAGAACUGAGAUCAAUAGUACCCGUAUUAACGGGUGA",
         "Rosalind sample"),
        ("AUGAAAUUUGGGUAA",
         "Short gene: Met-Lys-Phe-Gly-Stop"),
        ("UUUAUGCCCUAG",
         "Start codon not at beginning"),
    ]

    for rna, label in rna_sequences:
        protein = translate_rna(rna)
        full = translate_all_codons(rna)
        print(f"{label}")
        print(f"  RNA:     {rna}")
        print(f"  Protein: {protein}")
        print(f"  Full:    {full}")
        print(f"  Length:  {len(protein)} amino acids")
        print()
