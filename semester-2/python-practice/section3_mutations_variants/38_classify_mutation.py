"""
Problem 38: Classify Mutation as Silent, Missense, or Nonsense

Biological Context:
    When a single nucleotide changes in a coding region of DNA, the resulting
    codon may encode:
      - The SAME amino acid  -> Silent (synonymous) mutation
      - A DIFFERENT amino acid -> Missense mutation
      - A STOP codon          -> Nonsense mutation

    The standard genetic code maps 64 codons to 20 amino acids plus stop signals.
    Understanding mutation classification is critical in clinical genomics for
    assessing the potential impact of variants on protein function.

Task:
    Given a reference codon and a mutant codon, classify the mutation type.
"""

# Standard genetic code: codon -> amino acid (or '*' for stop)
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Amino acid names for readable output
AA_NAMES: dict[str, str] = {
    "F": "Phe", "L": "Leu", "I": "Ile", "M": "Met", "V": "Val",
    "S": "Ser", "P": "Pro", "T": "Thr", "A": "Ala", "Y": "Tyr",
    "H": "His", "Q": "Gln", "N": "Asn", "K": "Lys", "D": "Asp",
    "E": "Glu", "C": "Cys", "W": "Trp", "R": "Arg", "G": "Gly",
    "*": "Stop",
}


def translate_codon(codon: str) -> str:
    """Translate a single DNA codon to its amino acid (or '*' for stop)."""
    codon = codon.upper()
    if len(codon) != 3:
        raise ValueError(f"Codon must be exactly 3 bases, got '{codon}'")
    if codon not in CODON_TABLE:
        raise ValueError(f"Invalid codon: '{codon}'")
    return CODON_TABLE[codon]


def classify_mutation(ref_codon: str, mut_codon: str) -> dict:
    """
    Classify a point mutation based on reference and mutant codons.

    Args:
        ref_codon: The original (reference) codon (3 bases).
        mut_codon: The mutated codon (3 bases).

    Returns:
        A dict with keys:
            - 'ref_codon', 'mut_codon': the input codons
            - 'ref_aa', 'mut_aa': the translated amino acids
            - 'classification': 'silent', 'missense', or 'nonsense'
    """
    ref_aa = translate_codon(ref_codon)
    mut_aa = translate_codon(mut_codon)

    if ref_aa == mut_aa:
        classification = "silent"
    elif mut_aa == "*":
        classification = "nonsense"
    else:
        classification = "missense"

    return {
        "ref_codon": ref_codon.upper(),
        "mut_codon": mut_codon.upper(),
        "ref_aa": ref_aa,
        "mut_aa": mut_aa,
        "ref_aa_name": AA_NAMES.get(ref_aa, "?"),
        "mut_aa_name": AA_NAMES.get(mut_aa, "?"),
        "classification": classification,
    }


if __name__ == "__main__":
    # --- Test cases covering all three mutation types ---
    test_cases = [
        # (ref_codon, mut_codon, expected_type)
        ("GCT", "GCC", "silent"),       # Ala -> Ala (both encode Alanine)
        ("GAG", "GTG", "missense"),     # Glu -> Val (sickle cell disease mutation!)
        ("CAG", "TAG", "nonsense"),     # Gln -> Stop
        ("TTT", "TTC", "silent"),       # Phe -> Phe
        ("AAG", "AGG", "missense"),     # Lys -> Arg
        ("TGG", "TGA", "nonsense"),     # Trp -> Stop
    ]

    print("=== Mutation Classification ===\n")
    for ref, mut, expected in test_cases:
        result = classify_mutation(ref, mut)
        status = "OK" if result["classification"] == expected else "MISMATCH"
        print(
            f"  {result['ref_codon']} -> {result['mut_codon']}  |  "
            f"{result['ref_aa_name']} ({result['ref_aa']}) -> "
            f"{result['mut_aa_name']} ({result['mut_aa']})  |  "
            f"{result['classification'].upper():10s} [{status}]"
        )

    # --- Classify all mutations for a coding sequence ---
    print("\n=== Classifying mutations along a coding sequence ===\n")
    ref_cds = "ATGGCTGAGTAA"  # Met-Ala-Glu-Stop
    mut_cds = "ATGGCCGAATAA"  # Met-Ala-Glu-Stop (first silent, second silent)

    print(f"Reference CDS: {ref_cds}")
    print(f"Mutant CDS:    {mut_cds}\n")

    for i in range(0, len(ref_cds), 3):
        rc = ref_cds[i:i+3]
        mc = mut_cds[i:i+3]
        if rc != mc:
            res = classify_mutation(rc, mc)
            print(
                f"  Codon {i//3 + 1} (pos {i+1}-{i+3}): "
                f"{res['ref_codon']}->{res['mut_codon']}  "
                f"{res['ref_aa_name']}->{res['mut_aa_name']}  "
                f"=> {res['classification']}"
            )
        else:
            print(f"  Codon {i//3 + 1} (pos {i+1}-{i+3}): {rc} -> no change")
