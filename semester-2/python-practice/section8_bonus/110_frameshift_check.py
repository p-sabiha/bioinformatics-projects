"""
Problem 110: Determine Whether a Variant Causes Frameshift or In-Frame Change

In coding regions, insertions/deletions (indels) that are NOT multiples
of 3 bases shift the reading frame -- a frameshift mutation. This usually
produces a truncated, non-functional protein.

Indels that ARE multiples of 3 are "in-frame" -- they add or remove
whole amino acids without disrupting the rest of the protein.
"""

from typing import Optional


CODON_TABLE = {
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


def translate(dna: str) -> str:
    """Translate DNA to protein, stopping at first stop codon.

    Args:
        dna: DNA coding sequence.

    Returns:
        Protein string (single-letter amino acid codes).
    """
    protein = []
    seq = dna.upper()
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = CODON_TABLE.get(codon, "?")
        if aa == "*":
            break
        protein.append(aa)
    return "".join(protein)


def classify_variant(
    ref: str, alt: str
) -> dict:
    """Classify a variant as SNV, insertion, deletion, or MNV.

    Args:
        ref: Reference allele.
        alt: Alternate allele.

    Returns:
        Dict with variant_type, length_change, is_indel.
    """
    ref = ref.upper()
    alt = alt.upper()
    ref_len = len(ref)
    alt_len = len(alt)

    if ref_len == 1 and alt_len == 1:
        return {"variant_type": "SNV", "length_change": 0, "is_indel": False}
    elif ref_len > alt_len:
        return {"variant_type": "deletion", "length_change": alt_len - ref_len, "is_indel": True}
    elif alt_len > ref_len:
        return {"variant_type": "insertion", "length_change": alt_len - ref_len, "is_indel": True}
    else:
        return {"variant_type": "MNV", "length_change": 0, "is_indel": False}


def check_frameshift(
    ref: str,
    alt: str,
) -> dict:
    """Determine whether an indel causes a frameshift.

    Args:
        ref: Reference allele.
        alt: Alternate allele.

    Returns:
        Dict with frameshift status and details.
    """
    classification = classify_variant(ref, alt)
    length_change = classification["length_change"]

    if not classification["is_indel"]:
        return {
            "is_frameshift": False,
            "variant_type": classification["variant_type"],
            "length_change": 0,
            "effect": "Not an indel -- no frameshift possible",
        }

    is_frameshift = length_change % 3 != 0

    if is_frameshift:
        effect = (
            f"FRAMESHIFT: {classification['variant_type']} of "
            f"{abs(length_change)} bp shifts reading frame"
        )
    else:
        aa_change = abs(length_change) // 3
        if length_change > 0:
            effect = f"In-frame insertion of {aa_change} amino acid(s)"
        else:
            effect = f"In-frame deletion of {aa_change} amino acid(s)"

    return {
        "is_frameshift": is_frameshift,
        "variant_type": classification["variant_type"],
        "length_change": length_change,
        "effect": effect,
    }


def apply_variant_to_cds(
    cds: str,
    position: int,
    ref: str,
    alt: str,
) -> dict:
    """Apply a variant to a coding sequence and show the protein effect.

    Args:
        cds: Reference coding DNA sequence.
        position: 0-based position within the CDS.
        ref: Reference allele.
        alt: Alternate allele.

    Returns:
        Dict with original and mutant protein, and frameshift analysis.
    """
    cds = cds.upper()
    ref = ref.upper()
    alt = alt.upper()

    # Verify ref matches the CDS at the given position
    actual_ref = cds[position:position + len(ref)]
    if actual_ref != ref:
        return {"error": f"Ref mismatch: expected '{ref}' but found '{actual_ref}' at pos {position}"}

    # Build mutant CDS
    mutant_cds = cds[:position] + alt + cds[position + len(ref):]

    # Translate both
    ref_protein = translate(cds)
    mut_protein = translate(mutant_cds)

    # Frameshift check
    fs_result = check_frameshift(ref, alt)

    # Find first amino acid difference
    first_diff = None
    for i in range(min(len(ref_protein), len(mut_protein))):
        if ref_protein[i] != mut_protein[i]:
            first_diff = i
            break
    if first_diff is None and len(ref_protein) != len(mut_protein):
        first_diff = min(len(ref_protein), len(mut_protein))

    return {
        "ref_cds_length": len(cds),
        "mut_cds_length": len(mutant_cds),
        "ref_protein": ref_protein,
        "mut_protein": mut_protein,
        "ref_protein_length": len(ref_protein),
        "mut_protein_length": len(mut_protein),
        "first_aa_change": first_diff,
        "is_frameshift": fs_result["is_frameshift"],
        "effect": fs_result["effect"],
        "variant_type": fs_result["variant_type"],
    }


if __name__ == "__main__":
    print("=== Frameshift Detection ===\n")

    # --- Quick classification of different indels ---
    print("--- Indel Classification ---")
    test_variants = [
        ("A", "G", "SNV"),
        ("ATG", "A", "2bp deletion (frameshift)"),
        ("A", "ATCG", "3bp insertion (in-frame)"),
        ("ATGC", "A", "3bp deletion (in-frame)"),
        ("A", "AT", "1bp insertion (frameshift)"),
        ("AT", "ATCGATCG", "6bp insertion (in-frame)"),
        ("ATCG", "AT", "2bp deletion (frameshift)"),
    ]

    for ref, alt, description in test_variants:
        result = check_frameshift(ref, alt)
        status = "FRAMESHIFT" if result["is_frameshift"] else "in-frame"
        print(f"  {ref:>8} -> {alt:<8}  [{status:>10}]  {result['effect']}")

    # --- Full CDS analysis ---
    print("\n--- Full CDS Effect Analysis ---")
    # Reference CDS: ATG GCT AAA GAT TTT GCT TAA
    # Protein:        M   A   K   D   F   A  (stop)
    cds = "ATGGCTAAAGATTTTGCTTAA"

    print(f"Reference CDS: {cds}")
    print(f"Reference protein: {translate(cds)}\n")

    # Test different mutations
    mutations = [
        {"pos": 3, "ref": "G", "alt": "A", "desc": "SNV in codon 2 (GCT->ACT)"},
        {"pos": 6, "ref": "AAA", "alt": "A", "desc": "2bp deletion (frameshift)"},
        {"pos": 6, "ref": "AAA", "alt": "GAT", "desc": "3bp substitution (in-frame MNV)"},
        {"pos": 6, "ref": "A", "alt": "AGGG", "desc": "3bp insertion (in-frame)"},
        {"pos": 9, "ref": "G", "alt": "GA", "desc": "1bp insertion (frameshift)"},
        {"pos": 3, "ref": "GCTAAA", "alt": "G", "desc": "5bp deletion (frameshift)"},
        {"pos": 3, "ref": "GCTAAA", "alt": "GCT", "desc": "3bp deletion (in-frame)"},
    ]

    for mut in mutations:
        print(f"  Mutation: {mut['desc']}")
        print(f"    pos={mut['pos']}, {mut['ref']} -> {mut['alt']}")
        result = apply_variant_to_cds(cds, mut["pos"], mut["ref"], mut["alt"])

        if "error" in result:
            print(f"    ERROR: {result['error']}")
        else:
            print(f"    {result['effect']}")
            print(f"    Ref protein ({result['ref_protein_length']} aa): {result['ref_protein']}")
            print(f"    Mut protein ({result['mut_protein_length']} aa): {result['mut_protein']}")
            if result["first_aa_change"] is not None:
                pos = result["first_aa_change"]
                ref_aa = result["ref_protein"][pos] if pos < len(result["ref_protein"]) else "-"
                mut_aa = result["mut_protein"][pos] if pos < len(result["mut_protein"]) else "-"
                print(f"    First change at amino acid {pos + 1}: {ref_aa} -> {mut_aa}")
        print()
