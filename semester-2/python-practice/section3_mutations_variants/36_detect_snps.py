"""
Problem 36: Detect SNPs (Single Nucleotide Polymorphisms) Between Two Sequences

Biological Context:
    A Single Nucleotide Polymorphism (SNP) is a variation at a single position in a
    DNA sequence among individuals. SNPs are the most common type of genetic variation
    and serve as biological markers for locating genes associated with disease.
    For example, if at position 100 in a gene, most people have an 'A' but some have
    a 'G', that position is considered a SNP.

    Comparing a reference sequence to a sample sequence and identifying positions
    where single bases differ is the most basic form of SNP detection.

Task:
    Given a reference DNA sequence and a sample DNA sequence of the same length,
    identify all positions where the bases differ (i.e., detect SNPs).
"""


def detect_snps(reference: str, sample: str) -> list[dict]:
    """
    Detect SNPs between a reference and sample sequence.

    Args:
        reference: The reference DNA sequence (e.g., from a reference genome).
        sample: The sample DNA sequence to compare against the reference.

    Returns:
        A list of dicts, each describing one SNP with keys:
            - 'position': 1-based position of the SNP
            - 'ref_base': the base in the reference
            - 'sample_base': the base in the sample
    """
    if len(reference) != len(sample):
        raise ValueError("Sequences must be the same length for SNP detection.")

    snps = []
    for i in range(len(reference)):
        ref_base = reference[i].upper()
        sam_base = sample[i].upper()
        if ref_base != sam_base:
            snps.append({
                "position": i + 1,  # 1-based
                "ref_base": ref_base,
                "sample_base": sam_base,
            })
    return snps


def format_snp_report(snps: list[dict]) -> str:
    """Return a human-readable report of detected SNPs."""
    if not snps:
        return "No SNPs detected."
    lines = [f"Detected {len(snps)} SNP(s):"]
    for snp in snps:
        lines.append(
            f"  Position {snp['position']}: {snp['ref_base']} -> {snp['sample_base']}"
        )
    return "\n".join(lines)


if __name__ == "__main__":
    # --- Sample data ---
    # A short stretch of a hypothetical gene region
    reference_seq = "ATCGATCGATCGATCGATCGATCGATCGATCG"
    sample_seq    = "ATCAATCGATCTATCGATCGATCGAACGATCG"
    #                   ^          ^              ^
    # Differences at positions 4 (G->A), 12 (G->T), 26 (T->A)

    print("Reference:", reference_seq)
    print("Sample:   ", sample_seq)
    print()

    snps = detect_snps(reference_seq, sample_seq)
    print(format_snp_report(snps))

    print("\n--- Second example: longer sequences ---")
    ref2 = "GATTACACAGATTACACAGATTACACA"
    sam2 = "GATTACCCAGATTACATAGATTACGCA"
    #             ^           ^          ^
    print(f"Reference: {ref2}")
    print(f"Sample:    {sam2}")
    print()
    snps2 = detect_snps(ref2, sam2)
    print(format_snp_report(snps2))
