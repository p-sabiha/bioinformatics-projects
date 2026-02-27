"""
Problem 30: Compare Protein Sequences Using a Scoring Matrix

Protein sequence comparison is more nuanced than DNA comparison because:
    - There are 20 amino acids (vs 4 nucleotides).
    - Amino acids have different chemical properties.
    - Conservative substitutions (e.g., Leu -> Ile) are common and tolerable.
    - Non-conservative substitutions (e.g., Gly -> Trp) are rare and often harmful.

This script:
    1. Defines amino acid property groups for scoring.
    2. Implements a simplified BLOSUM-like scoring matrix.
    3. Aligns and scores protein sequences.
    4. Reports identity, similarity, and detailed comparison.
"""

# ============================================================================
# Amino Acid Properties
# ============================================================================
AA_PROPERTIES: dict[str, dict] = {
    # Nonpolar / Hydrophobic
    "G": {"name": "Glycine",       "group": "nonpolar",   "charge": "neutral"},
    "A": {"name": "Alanine",       "group": "nonpolar",   "charge": "neutral"},
    "V": {"name": "Valine",        "group": "nonpolar",   "charge": "neutral"},
    "L": {"name": "Leucine",       "group": "nonpolar",   "charge": "neutral"},
    "I": {"name": "Isoleucine",    "group": "nonpolar",   "charge": "neutral"},
    "P": {"name": "Proline",       "group": "nonpolar",   "charge": "neutral"},
    "F": {"name": "Phenylalanine", "group": "aromatic",   "charge": "neutral"},
    "W": {"name": "Tryptophan",    "group": "aromatic",   "charge": "neutral"},
    "M": {"name": "Methionine",    "group": "nonpolar",   "charge": "neutral"},
    # Polar / Uncharged
    "S": {"name": "Serine",        "group": "polar",      "charge": "neutral"},
    "T": {"name": "Threonine",     "group": "polar",      "charge": "neutral"},
    "C": {"name": "Cysteine",      "group": "polar",      "charge": "neutral"},
    "Y": {"name": "Tyrosine",      "group": "aromatic",   "charge": "neutral"},
    "N": {"name": "Asparagine",    "group": "polar",      "charge": "neutral"},
    "Q": {"name": "Glutamine",     "group": "polar",      "charge": "neutral"},
    # Positively charged
    "K": {"name": "Lysine",        "group": "positive",   "charge": "positive"},
    "R": {"name": "Arginine",      "group": "positive",   "charge": "positive"},
    "H": {"name": "Histidine",     "group": "positive",   "charge": "positive"},
    # Negatively charged
    "D": {"name": "Aspartate",     "group": "negative",   "charge": "negative"},
    "E": {"name": "Glutamate",     "group": "negative",   "charge": "negative"},
}


def build_scoring_matrix() -> dict[tuple[str, str], int]:
    """
    Build a simplified BLOSUM-like scoring matrix based on amino acid properties.

    Scoring rules:
        - Identity: +4
        - Same property group: +2
        - Same charge (non-neutral): +1
        - Different groups: -1
        - Very different (e.g., charged vs nonpolar): -2
    """
    matrix: dict[tuple[str, str], int] = {}

    for aa1, props1 in AA_PROPERTIES.items():
        for aa2, props2 in AA_PROPERTIES.items():
            if aa1 == aa2:
                matrix[(aa1, aa2)] = 4
            elif props1["group"] == props2["group"]:
                matrix[(aa1, aa2)] = 2
            elif props1["charge"] == props2["charge"] and props1["charge"] != "neutral":
                matrix[(aa1, aa2)] = 1
            elif (
                (props1["group"] in ("nonpolar", "aromatic") and props2["charge"] != "neutral")
                or (props2["group"] in ("nonpolar", "aromatic") and props1["charge"] != "neutral")
            ):
                matrix[(aa1, aa2)] = -2
            else:
                matrix[(aa1, aa2)] = -1

    return matrix


SCORING_MATRIX = build_scoring_matrix()


def align_proteins(
    seq1: str, seq2: str, gap_penalty: int = -3
) -> tuple[str, str, int]:
    """
    Align two protein sequences using Needleman-Wunsch with the scoring matrix.
    """
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap_penalty
    for j in range(n + 1):
        dp[0][j] = j * gap_penalty

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            score = SCORING_MATRIX.get((seq1[i - 1], seq2[j - 1]), -1)
            diag = dp[i - 1][j - 1] + score
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diag, up, left)

    # Traceback
    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            score = SCORING_MATRIX.get((seq1[i - 1], seq2[j - 1]), -1)
            if dp[i][j] == dp[i - 1][j - 1] + score:
                a1.append(seq1[i - 1])
                a2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_penalty:
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
        elif j > 0:
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1
        else:
            break

    a1.reverse()
    a2.reverse()
    return "".join(a1), "".join(a2), dp[m][n]


def compare_proteins(
    aligned1: str, aligned2: str
) -> dict:
    """
    Compare two aligned protein sequences in detail.

    Returns:
        Dict with identity, similarity, and detailed position analysis.
    """
    length = len(aligned1)
    identical = 0
    similar = 0      # same group or positive score
    mismatched = 0
    gaps = 0
    details = []

    for pos in range(length):
        aa1 = aligned1[pos]
        aa2 = aligned2[pos]

        if aa1 == "-" or aa2 == "-":
            gaps += 1
            details.append((pos, aa1, aa2, "gap", 0))
        elif aa1 == aa2:
            identical += 1
            score = SCORING_MATRIX.get((aa1, aa2), 0)
            details.append((pos, aa1, aa2, "identical", score))
        else:
            score = SCORING_MATRIX.get((aa1, aa2), -1)
            group1 = AA_PROPERTIES.get(aa1, {}).get("group", "?")
            group2 = AA_PROPERTIES.get(aa2, {}).get("group", "?")
            if score > 0:
                similar += 1
                details.append((pos, aa1, aa2, f"similar ({group1})", score))
            else:
                mismatched += 1
                details.append((pos, aa1, aa2, f"different ({group1} vs {group2})", score))

    non_gap = length - gaps
    return {
        "alignment_length": length,
        "identical": identical,
        "similar": similar,
        "mismatched": mismatched,
        "gaps": gaps,
        "identity_pct": (identical / non_gap * 100) if non_gap > 0 else 0,
        "similarity_pct": ((identical + similar) / non_gap * 100) if non_gap > 0 else 0,
        "details": details,
    }


def format_protein_alignment(aligned1: str, aligned2: str) -> str:
    """Create a visual alignment with match annotation line."""
    middle = []
    for a, b in zip(aligned1, aligned2):
        if a == "-" or b == "-":
            middle.append(" ")
        elif a == b:
            middle.append("|")  # identical
        elif SCORING_MATRIX.get((a, b), -1) > 0:
            middle.append("+")  # conservative substitution
        else:
            middle.append(".")  # non-conservative
    return f"  {aligned1}\n  {''.join(middle)}\n  {aligned2}"


if __name__ == "__main__":
    # --- Example 1: Hemoglobin alpha vs beta subunit (simplified) ---
    print("=" * 60)
    print("Protein Sequence Comparison")
    print("=" * 60)

    # Simplified hemoglobin-like sequences
    prot1 = "MVLSPADKTNVKAAWGKVGA"  # alpha-like
    prot2 = "MVHLTPEEKSAVTALWGKVNV"  # beta-like

    print(f"\nProtein 1 (alpha-like): {prot1}")
    print(f"Protein 2 (beta-like):  {prot2}")

    aln1, aln2, score = align_proteins(prot1, prot2)

    print(f"\nAlignment (score = {score}):")
    print(format_protein_alignment(aln1, aln2))
    print("  (| = identical, + = conservative, . = non-conservative)")

    comparison = compare_proteins(aln1, aln2)
    print(f"\nComparison Statistics:")
    print(f"  Alignment length: {comparison['alignment_length']}")
    print(f"  Identical:        {comparison['identical']} ({comparison['identity_pct']:.1f}%)")
    print(f"  Similar:          {comparison['similar']}")
    print(f"  Total similarity: {comparison['similarity_pct']:.1f}%")
    print(f"  Mismatched:       {comparison['mismatched']}")
    print(f"  Gaps:             {comparison['gaps']}")

    # --- Example 2: Highly similar proteins ---
    print("\n" + "=" * 60)
    print("Highly Similar Proteins (e.g., orthologs)")
    print("=" * 60)

    prot3 = "MVLSPADKTNVK"
    prot4 = "MVLSAADKTNVK"  # one conservative substitution P->A

    aln3, aln4, score3 = align_proteins(prot3, prot4)
    print(f"\nProtein 1: {prot3}")
    print(f"Protein 2: {prot4}")
    print(f"\nAlignment:")
    print(format_protein_alignment(aln3, aln4))

    comp3 = compare_proteins(aln3, aln4)
    print(f"\n  Identity:   {comp3['identity_pct']:.1f}%")
    print(f"  Similarity: {comp3['similarity_pct']:.1f}%")

    # Show substitution details
    print(f"\n  Position-by-position differences:")
    for pos, aa1, aa2, category, sc in comp3["details"]:
        if category != "identical":
            print(f"    Position {pos}: {aa1} -> {aa2}  ({category}, score={sc})")

    # --- Example 3: Show scoring matrix subset ---
    print("\n" + "=" * 60)
    print("Scoring Matrix Subset (hydrophobic amino acids)")
    print("=" * 60)

    subset = "GAVLIF"
    header = "     " + "  ".join(f"{aa:>3}" for aa in subset)
    print(header)
    for aa1 in subset:
        row = f"  {aa1}  "
        for aa2 in subset:
            row += f"{SCORING_MATRIX[(aa1, aa2)]:>3}  "
        print(row)
