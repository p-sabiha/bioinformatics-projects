"""
Problem 25: Score Alignment Using a Substitution Matrix

A substitution matrix assigns a score to each possible pair of aligned
characters. In bioinformatics:
    - For DNA: Simple match/mismatch or transition/transversion matrices.
    - For proteins: BLOSUM or PAM matrices encode evolutionary likelihoods.

Why substitution matrices matter:
    - Not all mismatches are equal. For example, a mutation between
      chemically similar amino acids (e.g., Leucine <-> Isoleucine)
      is more likely than between dissimilar ones (e.g., Glycine <-> Tryptophan).
    - BLOSUM62 is derived from observed substitution frequencies in conserved
      protein blocks.

This script implements:
    1. A simple DNA scoring matrix (with transition/transversion distinction).
    2. A simplified BLOSUM-like protein scoring matrix.
    3. Functions to score a pairwise alignment using these matrices.
"""


# ============================================================================
# DNA Substitution Matrix
# Transitions (purine<->purine or pyrimidine<->pyrimidine) are scored higher
# than transversions (purine<->pyrimidine) because they occur more frequently.
# ============================================================================
DNA_MATRIX: dict[tuple[str, str], int] = {}

_DNA_SCORES = {
    # Match scores
    ("A", "A"): 5, ("T", "T"): 5, ("G", "G"): 5, ("C", "C"): 5,
    # Transitions (more common mutations): score = -1
    ("A", "G"): -1, ("G", "A"): -1,  # purine <-> purine
    ("C", "T"): -1, ("T", "C"): -1,  # pyrimidine <-> pyrimidine
    # Transversions (less common): score = -3
    ("A", "C"): -3, ("C", "A"): -3,
    ("A", "T"): -3, ("T", "A"): -3,
    ("G", "C"): -3, ("C", "G"): -3,
    ("G", "T"): -3, ("T", "G"): -3,
}
DNA_MATRIX.update(_DNA_SCORES)


# ============================================================================
# Simplified BLOSUM-like Protein Substitution Matrix
# This covers a subset of amino acids for educational purposes.
# Positive scores = favorable substitutions; Negative = unfavorable.
# ============================================================================
_AMINO_ACIDS = "ARNDCQEGHILKMFPSTWYV"

# Simplified scoring: identity = 4, similar = 1, neutral = 0, dissimilar = -2
_BLOSUM_SIMPLE: dict[tuple[str, str], int] = {}

# Group amino acids by chemical properties for similarity scoring
_AA_GROUPS = {
    "nonpolar_aliphatic": set("GAVLIP"),
    "nonpolar_aromatic": set("FWY"),
    "polar_uncharged": set("STCMNQ"),
    "positively_charged": set("KRH"),
    "negatively_charged": set("DE"),
}


def _get_aa_group(aa: str) -> str:
    """Return the chemical property group of an amino acid."""
    for group_name, members in _AA_GROUPS.items():
        if aa in members:
            return group_name
    return "unknown"


# Build the simplified BLOSUM matrix
for aa1 in _AMINO_ACIDS:
    for aa2 in _AMINO_ACIDS:
        if aa1 == aa2:
            _BLOSUM_SIMPLE[(aa1, aa2)] = 4   # identity
        elif _get_aa_group(aa1) == _get_aa_group(aa2):
            _BLOSUM_SIMPLE[(aa1, aa2)] = 1   # same chemical group
        else:
            _BLOSUM_SIMPLE[(aa1, aa2)] = -2  # different groups

PROTEIN_MATRIX = _BLOSUM_SIMPLE


def score_alignment(
    aligned_seq1: str,
    aligned_seq2: str,
    matrix: dict[tuple[str, str], int],
    gap_penalty: int = -4,
) -> tuple[int, list[tuple[int, str, str, int]]]:
    """
    Score an alignment using a substitution matrix.

    Args:
        aligned_seq1: First aligned sequence (may contain '-' for gaps).
        aligned_seq2: Second aligned sequence (may contain '-' for gaps).
        matrix: Substitution matrix as dict mapping (char1, char2) -> score.
        gap_penalty: Penalty for each gap character.

    Returns:
        Tuple of (total_score, list of per-position details).
        Each detail is (position, char1, char2, score).
    """
    if len(aligned_seq1) != len(aligned_seq2):
        raise ValueError("Aligned sequences must be the same length.")

    total_score = 0
    details = []

    for pos in range(len(aligned_seq1)):
        c1 = aligned_seq1[pos]
        c2 = aligned_seq2[pos]

        if c1 == "-" or c2 == "-":
            score = gap_penalty
        elif (c1, c2) in matrix:
            score = matrix[(c1, c2)]
        else:
            score = 0  # unknown pair

        total_score += score
        details.append((pos, c1, c2, score))

    return total_score, details


def lookup_score(
    char1: str, char2: str, matrix: dict[tuple[str, str], int]
) -> int:
    """Look up the substitution score for a pair of characters."""
    return matrix.get((char1, char2), 0)


def print_matrix_subset(
    chars: str, matrix: dict[tuple[str, str], int], title: str = ""
) -> None:
    """Print a portion of the substitution matrix as a table."""
    if title:
        print(f"\n{title}")
    header = "     " + "  ".join(f"{c:>3}" for c in chars)
    print(header)
    for c1 in chars:
        row = f"  {c1}  "
        for c2 in chars:
            val = matrix.get((c1, c2), 0)
            row += f"{val:>3}  "
        print(row)


if __name__ == "__main__":
    # --- Example 1: DNA alignment scoring ---
    print("=" * 60)
    print("Scoring a DNA Alignment with Substitution Matrix")
    print("=" * 60)

    print_matrix_subset("ATGC", DNA_MATRIX, "DNA Substitution Matrix:")

    dna_aln1 = "AGTC-GATC"
    dna_aln2 = "AGAC-GTTC"
    #            || | || |

    total, details = score_alignment(dna_aln1, dna_aln2, DNA_MATRIX, gap_penalty=-4)

    print(f"\nAligned Seq 1: {dna_aln1}")
    print(f"Aligned Seq 2: {dna_aln2}")
    print(f"\nPosition-by-position scoring:")
    print(f"  {'Pos':>3}  {'S1':>3}  {'S2':>3}  {'Score':>5}  {'Type'}")
    print(f"  {'---':>3}  {'--':>3}  {'--':>3}  {'-----':>5}  {'----'}")

    for pos, c1, c2, score in details:
        if c1 == "-" or c2 == "-":
            kind = "gap"
        elif c1 == c2:
            kind = "match"
        else:
            kind = "mismatch"
        print(f"  {pos:>3}    {c1}    {c2}  {score:>5}  {kind}")

    print(f"\n  Total alignment score: {total}")

    # --- Example 2: Protein alignment scoring ---
    print("\n" + "=" * 60)
    print("Scoring a Protein Alignment with BLOSUM-like Matrix")
    print("=" * 60)

    subset = "GAVLIFDE"
    print_matrix_subset(subset, PROTEIN_MATRIX, "Simplified BLOSUM Matrix (subset):")

    prot_aln1 = "MVLSPA-DK"
    prot_aln2 = "MVLSAA-EK"
    #            ||||.| |.|

    total2, details2 = score_alignment(
        prot_aln1, prot_aln2, PROTEIN_MATRIX, gap_penalty=-4
    )

    print(f"\nAligned Prot 1: {prot_aln1}")
    print(f"Aligned Prot 2: {prot_aln2}")
    print(f"\nPosition-by-position scoring:")
    for pos, c1, c2, score in details2:
        if c1 == "-" or c2 == "-":
            kind = "gap"
        elif c1 == c2:
            kind = f"identity ({c1})"
        elif _get_aa_group(c1) == _get_aa_group(c2):
            kind = f"similar ({_get_aa_group(c1)})"
        else:
            kind = "dissimilar"
        print(f"  Pos {pos}: {c1} vs {c2} -> score {score:>3}  ({kind})")

    print(f"\n  Total protein alignment score: {total2}")

    # --- Example 3: Compare transition vs transversion ---
    print("\n" + "=" * 60)
    print("Transition vs Transversion Scoring:")
    print(f"  A -> G (transition, purine->purine):    {lookup_score('A', 'G', DNA_MATRIX)}")
    print(f"  C -> T (transition, pyrimidine->pyrim): {lookup_score('C', 'T', DNA_MATRIX)}")
    print(f"  A -> C (transversion, purine->pyrim):   {lookup_score('A', 'C', DNA_MATRIX)}")
    print(f"  G -> T (transversion, purine->pyrim):   {lookup_score('G', 'T', DNA_MATRIX)}")
