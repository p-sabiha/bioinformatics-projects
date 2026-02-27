"""
Problem 12: Calculate Molecular Weight of a Protein Sequence
==============================================================
Given a protein sequence (single-letter amino acid codes), calculate
its molecular weight.

Concept:
    Each amino acid has a characteristic molecular weight (in Daltons).
    The total molecular weight of a protein is approximately the sum of
    its amino acid residue weights, plus one water molecule (18.02 Da)
    because peptide bond formation releases water for each bond, but the
    terminal ends retain their H and OH groups.

    More precisely: MW = sum(residue weights) + 18.02
    (Each residue weight already accounts for the water lost during
    peptide bond formation.)

    Average molecular weights are used here (not monoisotopic).
"""

# Average molecular weights of amino acid residues (Daltons)
# These are residue masses (amino acid - H2O for the peptide bond)
AMINO_ACID_WEIGHTS: dict[str, float] = {
    "A":  71.04,   # Alanine
    "R": 156.10,   # Arginine
    "N": 114.04,   # Asparagine
    "D": 115.03,   # Aspartic acid
    "C": 103.01,   # Cysteine
    "E": 129.04,   # Glutamic acid
    "Q": 128.06,   # Glutamine
    "G":  57.02,   # Glycine
    "H": 137.06,   # Histidine
    "I": 113.08,   # Isoleucine
    "L": 113.08,   # Leucine
    "K": 128.09,   # Lysine
    "M": 131.04,   # Methionine
    "F": 147.07,   # Phenylalanine
    "P":  97.05,   # Proline
    "S":  87.03,   # Serine
    "T": 101.05,   # Threonine
    "W": 186.08,   # Tryptophan
    "Y": 163.06,   # Tyrosine
    "V":  99.07,   # Valine
}

WATER_MASS = 18.02  # Da


def molecular_weight(protein: str) -> float:
    """Calculate the molecular weight of a protein sequence.

    Args:
        protein: A protein sequence using single-letter amino acid codes.

    Returns:
        Molecular weight in Daltons (Da).

    Raises:
        ValueError: If an unknown amino acid character is encountered.
    """
    protein = protein.upper()
    total = 0.0
    for aa in protein:
        if aa not in AMINO_ACID_WEIGHTS:
            raise ValueError(f"Unknown amino acid: '{aa}'")
        total += AMINO_ACID_WEIGHTS[aa]
    # Add water for the terminal ends
    total += WATER_MASS
    return total


if __name__ == "__main__":
    proteins = [
        ("MKFVL", "Short peptide"),
        ("MAGICWAND", "Fun sequence"),
        ("SKADYEK", "Insulin fragment-like"),
        ("MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNG", "Ubiquitin partial"),
    ]

    for seq, label in proteins:
        try:
            mw = molecular_weight(seq)
            print(f"{label}: {seq}")
            print(f"  Length: {len(seq)} amino acids")
            print(f"  Molecular Weight: {mw:.2f} Da")
            if mw > 1000:
                print(f"                    {mw / 1000:.2f} kDa")
            print()
        except ValueError as e:
            print(f"{label}: {seq}")
            print(f"  Error: {e}")
            print()
