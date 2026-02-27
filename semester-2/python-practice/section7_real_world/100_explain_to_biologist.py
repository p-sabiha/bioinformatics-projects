"""
Problem 100: Explain Python Solution to a Biologist

This file solves a real bioinformatics task -- finding variants in a gene
and predicting their effect -- but is written so that a biologist with
NO programming background can follow the logic.

Every function has plain-English docstrings. Every step is printed in
human-readable language. No jargon without explanation.
"""


# ============================================================
# WHAT THIS PROGRAM DOES (in plain English):
#
# 1. We have a reference DNA sequence for a gene.
# 2. We have a patient's DNA sequence for the same gene.
# 3. We compare them base-by-base to find differences (variants).
# 4. We check if those differences change the protein.
# 5. We report which changes are "silent" (no effect) vs
#    "missense" (changes the amino acid).
# ============================================================


# --- THE GENETIC CODE ---
# This table converts every 3-letter DNA code (codon) into an
# amino acid. For example, ATG always codes for Methionine (M).
# Three codons (TAA, TAG, TGA) mean "stop here."

GENETIC_CODE = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "STOP", "TAG": "STOP",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "STOP", "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}


def find_differences(reference: str, patient: str) -> list[dict]:
    """Compare two DNA sequences base-by-base and find all differences.

    Think of it like proofreading: we line up the reference and patient
    sequences side by side and mark every position where they disagree.

    Args:
        reference: The "normal" DNA sequence (from a reference genome).
        patient: The patient's DNA sequence for the same region.

    Returns:
        A list of differences. Each difference tells us:
        - position: where in the sequence (counting from 1)
        - ref_base: what the reference has
        - patient_base: what the patient has
    """
    differences = []
    # Walk through both sequences at the same time
    for i in range(min(len(reference), len(patient))):
        if reference[i] != patient[i]:
            differences.append({
                "position": i + 1,    # Biologists count from 1, not 0
                "ref_base": reference[i],
                "patient_base": patient[i],
            })
    return differences


def translate_to_protein(dna_sequence: str) -> list[str]:
    """Convert a DNA sequence into a list of amino acids.

    DNA is read in groups of 3 letters (codons). Each codon specifies
    one amino acid. For example: ATG -> Methionine, GCT -> Alanine.

    Args:
        dna_sequence: A DNA string (should be a multiple of 3 in length).

    Returns:
        A list of amino acid names.
    """
    amino_acids = []
    # Read 3 bases at a time
    for i in range(0, len(dna_sequence) - 2, 3):
        codon = dna_sequence[i:i + 3]
        amino_acid = GENETIC_CODE.get(codon, "???")
        if amino_acid == "STOP":
            break
        amino_acids.append(amino_acid)
    return amino_acids


def classify_variant(
    position: int,
    ref_base: str,
    patient_base: str,
    reference_dna: str,
    patient_dna: str,
) -> dict:
    """Determine whether a DNA change affects the protein.

    There are two main outcomes:
    - "Silent" (synonymous): The DNA changed, but the amino acid stays
      the same. Like a spelling variant that doesn't change meaning.
    - "Missense": The DNA change causes a DIFFERENT amino acid.
      This may affect protein function.

    Args:
        position: 1-based position of the variant.
        ref_base: Reference base at that position.
        patient_base: Patient's base at that position.
        reference_dna: Full reference DNA sequence.
        patient_dna: Full patient DNA sequence.

    Returns:
        A dictionary describing the variant and its effect.
    """
    # Figure out which codon (group of 3) this position falls in
    # Position is 1-based, so we convert to 0-based for calculation
    zero_based = position - 1
    codon_number = zero_based // 3   # Which codon (0-indexed)
    codon_start = codon_number * 3   # Start of that codon in the sequence

    # Extract the codon from reference and patient
    ref_codon = reference_dna[codon_start:codon_start + 3]
    patient_codon = patient_dna[codon_start:codon_start + 3]

    # Look up what amino acid each codon makes
    ref_amino_acid = GENETIC_CODE.get(ref_codon, "???")
    patient_amino_acid = GENETIC_CODE.get(patient_codon, "???")

    # Classify the effect
    if patient_amino_acid == "STOP":
        effect = "Nonsense (creates a premature stop - likely damaging)"
    elif ref_amino_acid == patient_amino_acid:
        effect = "Silent (amino acid unchanged - likely benign)"
    else:
        effect = "Missense (amino acid changed - may affect protein)"

    return {
        "position": position,
        "ref_base": ref_base,
        "patient_base": patient_base,
        "codon_number": codon_number + 1,  # 1-based for biologists
        "ref_codon": ref_codon,
        "patient_codon": patient_codon,
        "ref_amino_acid": ref_amino_acid,
        "patient_amino_acid": patient_amino_acid,
        "effect": effect,
    }


def print_report(
    gene_name: str,
    reference: str,
    patient: str,
    variants: list[dict],
    classifications: list[dict],
) -> None:
    """Print a human-readable report of the analysis.

    Args:
        gene_name: Name of the gene being analyzed.
        reference: Reference DNA sequence.
        patient: Patient DNA sequence.
        variants: List of variant dicts from find_differences().
        classifications: List of classification dicts.
    """
    print("=" * 65)
    print(f"VARIANT ANALYSIS REPORT FOR GENE: {gene_name}")
    print("=" * 65)

    print(f"\nReference DNA: {reference}")
    print(f"Patient   DNA: {patient}")

    # Show differences with markers
    diff_line = ""
    for i in range(len(reference)):
        if i < len(patient) and reference[i] != patient[i]:
            diff_line += "^"
        else:
            diff_line += " "
    print(f"Differences:   {diff_line}")

    # Show protein translation
    ref_protein = translate_to_protein(reference)
    pat_protein = translate_to_protein(patient)
    print(f"\nReference protein: {' - '.join(ref_protein)}")
    print(f"Patient   protein: {' - '.join(pat_protein)}")

    # Variant details
    print(f"\n--- Found {len(variants)} variant(s) ---")
    for v in classifications:
        print(f"\n  Variant at position {v['position']}:")
        print(f"    DNA change:    {v['ref_base']} -> {v['patient_base']}")
        print(f"    In codon #{v['codon_number']}: {v['ref_codon']} -> {v['patient_codon']}")
        print(f"    Amino acid:    {v['ref_amino_acid']} -> {v['patient_amino_acid']}")
        print(f"    Effect:        {v['effect']}")

    # Summary counts
    silent = sum(1 for c in classifications if "Silent" in c["effect"])
    missense = sum(1 for c in classifications if "Missense" in c["effect"])
    nonsense = sum(1 for c in classifications if "Nonsense" in c["effect"])

    print(f"\n--- Summary ---")
    print(f"  Silent (benign) variants:    {silent}")
    print(f"  Missense (protein-changing): {missense}")
    print(f"  Nonsense (stop-creating):    {nonsense}")
    print("=" * 65)


if __name__ == "__main__":
    # --------------------------------------------------------
    # EXAMPLE: A small gene with 3 variants in the patient
    # --------------------------------------------------------

    gene_name = "Example Gene"

    # Reference sequence: ATG GCT AAA GAT TTC GCT (= Met Ala Lys Asp Phe Ala)
    reference = "ATGGCTAAAGATTTTGCT"

    # Patient sequence: ATG GCC AAA GAT TTT GCT
    #                        ^               ^
    # Position 6: T->C (in codon GCT->GCC, both = Ala -> Silent!)
    # Position 15: T->T (no change actually -- let's make a real one)

    # Let's create a patient with meaningful changes:
    # Position 6:  T->C  (GCT->GCC = Ala->Ala = SILENT)
    # Position 8:  A->G  (AAA->AGA = Lys->Arg = MISSENSE)
    # Position 16: G->A  (GCT->ACT = Ala->Thr = MISSENSE)

    patient = "ATGGCCAGAGATTTTACT"
    #               ^ ^          ^

    print("This program compares a reference gene to a patient's version")
    print("and reports what differences exist and whether they matter.\n")

    # Step 1: Find where the sequences differ
    variants = find_differences(reference, patient)

    # Step 2: Classify each variant
    classifications = []
    for var in variants:
        classification = classify_variant(
            var["position"],
            var["ref_base"],
            var["patient_base"],
            reference,
            patient,
        )
        classifications.append(classification)

    # Step 3: Print the report
    print_report(gene_name, reference, patient, variants, classifications)
