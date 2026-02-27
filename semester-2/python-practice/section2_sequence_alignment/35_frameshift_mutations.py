"""
Problem 35: Detect Frameshift Mutations by Comparing Sequences

A frameshift mutation occurs when an insertion or deletion (indel) in a
coding DNA sequence is NOT a multiple of 3 nucleotides. Since codons are
read in triplets, such indels shift the reading frame for all downstream
codons, usually producing a completely different (and nonfunctional) protein.

Key concepts:
    - In-frame indel: Length is a multiple of 3 -> adds/removes whole codons
      without disrupting the reading frame.
    - Frameshift indel: Length is NOT a multiple of 3 -> shifts the reading
      frame, changing all downstream codons.

This script:
    1. Aligns a reference coding sequence to a sample sequence.
    2. Detects all indels and classifies them as frameshift or in-frame.
    3. Shows the effect on the protein translation.
"""

# Standard genetic code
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


def translate(dna: str) -> str:
    """
    Translate a DNA sequence into a protein sequence.
    Reads from the first position in triplets.
    """
    protein = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i + 3].upper()
        aa = CODON_TABLE.get(codon, "?")
        protein.append(aa)
    return "".join(protein)


def global_align(
    seq1: str, seq2: str,
    match: int = 1, mismatch: int = -1, gap: int = -2,
) -> tuple[str, str]:
    """Needleman-Wunsch global alignment."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            dp[i][j] = max(
                dp[i - 1][j - 1] + s,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap,
            )

    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                a1.append(seq1[i - 1])
                a2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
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
    return "".join(a1), "".join(a2)


def find_indels(aligned_ref: str, aligned_sample: str) -> list[dict]:
    """
    Find all indels in the alignment.

    Returns:
        List of dicts with keys: type, start, end, length, bases, ref_pos.
    """
    indels = []
    ref_pos = 0
    i = 0

    while i < len(aligned_ref):
        if aligned_ref[i] == "-":
            # Insertion in sample
            start = i
            bases = []
            while i < len(aligned_ref) and aligned_ref[i] == "-":
                bases.append(aligned_sample[i])
                i += 1
            indels.append({
                "type": "insertion",
                "aln_start": start,
                "aln_end": i,
                "length": len(bases),
                "bases": "".join(bases),
                "ref_pos": ref_pos,
            })
        elif aligned_sample[i] == "-":
            # Deletion in sample
            start = i
            start_ref = ref_pos
            bases = []
            while i < len(aligned_ref) and aligned_sample[i] == "-":
                bases.append(aligned_ref[i])
                ref_pos += 1
                i += 1
            indels.append({
                "type": "deletion",
                "aln_start": start,
                "aln_end": i,
                "length": len(bases),
                "bases": "".join(bases),
                "ref_pos": start_ref,
            })
        else:
            ref_pos += 1
            i += 1

    return indels


def classify_indels(indels: list[dict]) -> list[dict]:
    """
    Classify each indel as frameshift or in-frame.

    An indel is a frameshift if its length is NOT a multiple of 3.
    """
    for indel in indels:
        if indel["length"] % 3 == 0:
            indel["frameshift"] = False
            indel["classification"] = "in-frame"
            indel["frame_shift_amount"] = 0
        else:
            indel["frameshift"] = True
            indel["classification"] = "frameshift"
            indel["frame_shift_amount"] = indel["length"] % 3
    return indels


def detect_frameshifts(
    reference: str, sample: str
) -> tuple[str, str, list[dict], str, str]:
    """
    Full frameshift detection pipeline.

    Args:
        reference: Reference coding DNA sequence.
        sample: Sample coding DNA sequence.

    Returns:
        Tuple of:
            aligned_ref, aligned_sample: The aligned sequences.
            classified_indels: List of classified indels.
            ref_protein: Protein from reference.
            sample_protein: Protein from sample.
    """
    # Align sequences
    aln_ref, aln_sample = global_align(reference, sample)

    # Find and classify indels
    indels = find_indels(aln_ref, aln_sample)
    classified = classify_indels(indels)

    # Translate both sequences
    ref_protein = translate(reference)
    sample_protein = translate(sample)

    return aln_ref, aln_sample, classified, ref_protein, sample_protein


def show_reading_frames(dna: str, label: str = "Sequence") -> None:
    """Display a DNA sequence with codon boundaries marked."""
    codons = [dna[i:i + 3] for i in range(0, len(dna), 3)]
    codon_str = " ".join(codons)
    protein = translate(dna)

    # Align amino acids under their codons
    aa_str = "  ".join(f" {aa} " if len(codons[i]) == 3 else " ? " for i, aa in enumerate(protein))

    print(f"  DNA:     {codon_str}")
    print(f"  Protein: {aa_str}")


if __name__ == "__main__":
    # --- Example 1: Single-base insertion (frameshift) ---
    print("=" * 65)
    print("Frameshift Mutation Detection")
    print("=" * 65)

    # Reference: a simple coding sequence
    # ATG GCT GAT TCA GCT TAG -> M A D S A *
    ref1 = "ATGGCTGATTCAGCTTAG"
    # Sample: insertion of 'A' after position 5 -> shifts frame
    sam1 = "ATGGCTAGATTCAGCTTAG"

    print(f"\nReference: {ref1}")
    print(f"Sample:    {sam1}")

    aln_r, aln_s, indels, ref_prot, sam_prot = detect_frameshifts(ref1, sam1)

    print(f"\nAlignment:")
    print(f"  Ref:    {aln_r}")
    ml = ""
    for a, b in zip(aln_r, aln_s):
        if a == b:
            ml += "|"
        elif a == "-" or b == "-":
            ml += " "
        else:
            ml += "X"
    print(f"          {ml}")
    print(f"  Sample: {aln_s}")

    print(f"\nReference reading frame:")
    show_reading_frames(ref1, "Reference")
    print(f"\nSample reading frame:")
    show_reading_frames(sam1, "Sample")

    print(f"\nReference protein: {ref_prot}")
    print(f"Sample protein:    {sam_prot}")

    print(f"\nIndels detected: {len(indels)}")
    for ind in indels:
        print(f"  {ind['type'].upper()}: '{ind['bases']}' at ref pos {ind['ref_pos']}, "
              f"length={ind['length']}")
        print(f"    Classification: {ind['classification']}")
        if ind['frameshift']:
            print(f"    WARNING: This {ind['length']}-base {ind['type']} shifts the "
                  f"reading frame by {ind['frame_shift_amount']} position(s)!")

    # --- Example 2: In-frame deletion (3 bases) ---
    print(f"\n{'=' * 65}")
    print("In-Frame Deletion (No Frameshift)")
    print(f"{'=' * 65}")

    # ATG GCT GAT TCA GCT TAG -> M A D S A *
    ref2 = "ATGGCTGATTCAGCTTAG"
    # Delete codon 'GAT' -> ATG GCT TCA GCT TAG -> M A S A *
    sam2 = "ATGGCTTCAGCTTAG"

    print(f"\nReference: {ref2}")
    print(f"Sample:    {sam2}")

    aln_r2, aln_s2, indels2, ref_p2, sam_p2 = detect_frameshifts(ref2, sam2)

    print(f"\nAlignment:")
    print(f"  Ref:    {aln_r2}")
    print(f"  Sample: {aln_s2}")

    print(f"\nReference protein: {ref_p2}")
    print(f"Sample protein:    {sam_p2}")

    for ind in indels2:
        print(f"\n  {ind['type'].upper()}: '{ind['bases']}', length={ind['length']}")
        print(f"  Classification: {ind['classification']}")
        if not ind["frameshift"]:
            print(f"  This is an in-frame {ind['type']} - reading frame preserved.")

    # --- Example 3: Two-base deletion (frameshift) ---
    print(f"\n{'=' * 65}")
    print("Two-Base Deletion (Frameshift)")
    print(f"{'=' * 65}")

    # ATG GCT GAT TCA GCT TAG
    ref3 = "ATGGCTGATTCAGCTTAG"
    # Delete 'GA' from 'GAT' -> shifts everything downstream
    sam3 = "ATGGCTTTCAGCTTAG"

    print(f"\nReference: {ref3}")
    print(f"Sample:    {sam3}")

    aln_r3, aln_s3, indels3, ref_p3, sam_p3 = detect_frameshifts(ref3, sam3)

    print(f"\nAlignment:")
    print(f"  Ref:    {aln_r3}")
    print(f"  Sample: {aln_s3}")

    print(f"\nReference reading frame:")
    show_reading_frames(ref3)
    print(f"\nSample reading frame (after deletion):")
    show_reading_frames(sam3)

    print(f"\nReference protein: {ref_p3}")
    print(f"Sample protein:    {sam_p3}")

    for ind in indels3:
        print(f"\n  {ind['type'].upper()}: '{ind['bases']}', length={ind['length']}")
        print(f"  Classification: {ind['classification']}")
        if ind["frameshift"]:
            print(f"  FRAMESHIFT: All codons downstream of position {ind['ref_pos']} "
                  f"are shifted, producing a different protein.")

    # --- Summary ---
    print(f"\n{'=' * 65}")
    print("Quick Reference: Indel Length and Frame Effect")
    print(f"{'=' * 65}")
    print(f"  {'Length':>6}  {'Mod 3':>5}  {'Effect'}")
    print(f"  {'------':>6}  {'-----':>5}  {'------'}")
    for length in range(1, 10):
        mod3 = length % 3
        effect = "In-frame (no frameshift)" if mod3 == 0 else f"FRAMESHIFT (shift by {mod3})"
        print(f"  {length:>6}  {mod3:>5}  {effect}")
