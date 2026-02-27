"""
Problem 13: Count Amino Acid Frequency in a Protein Sequence
===============================================================
Given a protein sequence, count the frequency of each amino acid.

Concept:
    Amino acid composition is a basic property of proteins that can
    reveal information about:
    - Protein function (e.g., membrane proteins are rich in hydrophobic residues)
    - Organism bias (different organisms prefer different codons/amino acids)
    - Structural features (e.g., high cysteine content suggests disulfide bonds)

    The 20 standard amino acids are represented by single letters:
    A, R, N, D, C, E, Q, G, H, I, L, K, M, F, P, S, T, W, Y, V
"""

STANDARD_AMINO_ACIDS = "ARNDCEQGHILKMFPSTWYV"


def amino_acid_frequency(protein: str) -> dict[str, int]:
    """Count the frequency of each amino acid in a protein sequence.

    Args:
        protein: A protein sequence using single-letter codes.

    Returns:
        Dictionary mapping amino acid -> count (includes zeros).
    """
    protein = protein.upper()
    freq = {aa: 0 for aa in STANDARD_AMINO_ACIDS}
    for aa in protein:
        if aa in freq:
            freq[aa] += 1
    return freq


def amino_acid_percent(protein: str) -> dict[str, float]:
    """Calculate the percentage composition of each amino acid.

    Args:
        protein: A protein sequence using single-letter codes.

    Returns:
        Dictionary mapping amino acid -> percentage.
    """
    freq = amino_acid_frequency(protein)
    total = sum(freq.values())
    if total == 0:
        return {aa: 0.0 for aa in STANDARD_AMINO_ACIDS}
    return {aa: (count / total) * 100 for aa, count in freq.items()}


if __name__ == "__main__":
    protein = "MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHI"

    print(f"Protein: {protein}")
    print(f"Length:  {len(protein)} amino acids")
    print()

    freq = amino_acid_frequency(protein)
    pct = amino_acid_percent(protein)

    # Display sorted by frequency (descending)
    sorted_aa = sorted(freq.items(), key=lambda x: x[1], reverse=True)

    print(f"{'AA':<4} {'Count':<6} {'Percent':<8} {'Bar'}")
    print("-" * 40)
    for aa, count in sorted_aa:
        if count > 0:
            bar = "#" * count
            print(f"  {aa}    {count:<6} {pct[aa]:>5.1f}%   {bar}")

    print()
    print("Amino acids not found:")
    missing = [aa for aa, count in sorted_aa if count == 0]
    print(f"  {', '.join(missing) if missing else 'None'}")
