"""
Problem 34: Compare Reference vs Sample Sequence, Report Differences

In genomics, comparing a sample sequence against a reference genome is one
of the most common analyses. This comparison reveals:
    - SNPs (Single Nucleotide Polymorphisms): single-base substitutions.
    - Insertions: extra bases in the sample not in the reference.
    - Deletions: bases in the reference missing from the sample.

This script:
    1. Aligns a sample sequence to a reference.
    2. Identifies and classifies all differences.
    3. Generates a variant report (similar to a simplified VCF).
    4. Computes summary statistics.
"""


def global_align(
    ref: str, sample: str,
    match: int = 1, mismatch: int = -1, gap: int = -2,
) -> tuple[str, str]:
    """Needleman-Wunsch global alignment."""
    m, n = len(ref), len(sample)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            s = match if ref[i - 1] == sample[j - 1] else mismatch
            dp[i][j] = max(
                dp[i - 1][j - 1] + s,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap,
            )

    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if ref[i - 1] == sample[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                a1.append(ref[i - 1])
                a2.append(sample[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            a1.append(ref[i - 1])
            a2.append("-")
            i -= 1
        elif j > 0:
            a1.append("-")
            a2.append(sample[j - 1])
            j -= 1
        else:
            break

    a1.reverse()
    a2.reverse()
    return "".join(a1), "".join(a2)


def compare_ref_vs_sample(
    aligned_ref: str,
    aligned_sample: str,
    ref_name: str = "Reference",
    sample_name: str = "Sample",
    ref_start: int = 1,
) -> list[dict]:
    """
    Compare aligned reference and sample, reporting all differences.

    Args:
        aligned_ref: Aligned reference sequence.
        aligned_sample: Aligned sample sequence.
        ref_name: Name of the reference.
        sample_name: Name of the sample.
        ref_start: 1-based starting position for reference coordinates.

    Returns:
        List of variant dicts with keys:
            ref_pos: Position in reference (1-based).
            ref_allele: Reference base(s).
            sample_allele: Sample base(s).
            variant_type: 'SNP', 'insertion', or 'deletion'.
    """
    variants = []
    ref_pos = ref_start
    i = 0

    while i < len(aligned_ref):
        r = aligned_ref[i]
        s = aligned_sample[i]

        if r == s:
            # Match - no variant
            if r != "-":
                ref_pos += 1
            i += 1

        elif r == "-":
            # Gap in reference = insertion in sample
            ins_start = i
            ins_bases = []
            while i < len(aligned_ref) and aligned_ref[i] == "-":
                ins_bases.append(aligned_sample[i])
                i += 1
            variants.append({
                "ref_pos": ref_pos,
                "ref_allele": "-",
                "sample_allele": "".join(ins_bases),
                "variant_type": "insertion",
                "length": len(ins_bases),
            })

        elif s == "-":
            # Gap in sample = deletion from sample
            del_start = ref_pos
            del_bases = []
            while i < len(aligned_ref) and aligned_sample[i] == "-":
                del_bases.append(aligned_ref[i])
                ref_pos += 1
                i += 1
            variants.append({
                "ref_pos": del_start,
                "ref_allele": "".join(del_bases),
                "sample_allele": "-",
                "variant_type": "deletion",
                "length": len(del_bases),
            })

        else:
            # Mismatch = SNP
            variants.append({
                "ref_pos": ref_pos,
                "ref_allele": r,
                "sample_allele": s,
                "variant_type": "SNP",
                "length": 1,
            })
            ref_pos += 1
            i += 1

    return variants


def variant_summary(variants: list[dict]) -> dict:
    """Summarize the variants found."""
    snps = [v for v in variants if v["variant_type"] == "SNP"]
    insertions = [v for v in variants if v["variant_type"] == "insertion"]
    deletions = [v for v in variants if v["variant_type"] == "deletion"]

    return {
        "total_variants": len(variants),
        "snps": len(snps),
        "insertions": len(insertions),
        "deletions": len(deletions),
        "total_inserted_bases": sum(v["length"] for v in insertions),
        "total_deleted_bases": sum(v["length"] for v in deletions),
    }


def generate_variant_report(
    variants: list[dict],
    ref_name: str = "Reference",
    sample_name: str = "Sample",
) -> str:
    """
    Generate a text-based variant report (simplified VCF-like format).

    Returns:
        Multi-line string with the variant report.
    """
    lines = []
    lines.append(f"# Variant Report: {sample_name} vs {ref_name}")
    lines.append(f"# Total variants: {len(variants)}")
    lines.append(f"#")
    lines.append(f"# {'POS':>5}  {'TYPE':>10}  {'REF':>6}  {'SAMPLE':>6}  {'LEN':>3}")
    lines.append(f"# {'---':>5}  {'----':>10}  {'---':>6}  {'------':>6}  {'---':>3}")

    for v in variants:
        lines.append(
            f"  {v['ref_pos']:>5}  {v['variant_type']:>10}  "
            f"{v['ref_allele']:>6}  {v['sample_allele']:>6}  {v['length']:>3}"
        )

    return "\n".join(lines)


def identity_between_sequences(aligned_ref: str, aligned_sample: str) -> float:
    """Calculate percent identity between aligned sequences."""
    aligned_pairs = 0
    matches = 0
    for r, s in zip(aligned_ref, aligned_sample):
        if r != "-" and s != "-":
            aligned_pairs += 1
            if r == s:
                matches += 1
    return (matches / aligned_pairs * 100) if aligned_pairs > 0 else 0.0


if __name__ == "__main__":
    # --- Example 1: Compare a sample to a reference ---
    print("=" * 65)
    print("Reference vs Sample Sequence Comparison")
    print("=" * 65)

    reference = "ATCGATCGATCGATCGATCG"
    sample    = "ATCAATCGCCATCGAATCGATCG"
    # Differences: SNP at pos 4 (G>A), insertion CC, insertion A

    print(f"\nReference: {reference}  (length={len(reference)})")
    print(f"Sample:    {sample}  (length={len(sample)})")

    # Align
    aln_ref, aln_sample = global_align(reference, sample)
    print(f"\nAlignment:")
    print(f"  Ref:    {aln_ref}")
    # Match line
    ml = ""
    for r, s in zip(aln_ref, aln_sample):
        if r == s:
            ml += "|"
        elif r == "-" or s == "-":
            ml += " "
        else:
            ml += "X"
    print(f"          {ml}")
    print(f"  Sample: {aln_sample}")

    # Find variants
    variants = compare_ref_vs_sample(aln_ref, aln_sample)

    # Print report
    print(f"\n{generate_variant_report(variants)}")

    # Summary
    summary = variant_summary(variants)
    print(f"\nSummary:")
    print(f"  Total variants:       {summary['total_variants']}")
    print(f"  SNPs:                 {summary['snps']}")
    print(f"  Insertions:           {summary['insertions']} ({summary['total_inserted_bases']} bases)")
    print(f"  Deletions:            {summary['deletions']} ({summary['total_deleted_bases']} bases)")

    identity = identity_between_sequences(aln_ref, aln_sample)
    print(f"  Sequence identity:    {identity:.1f}%")

    # --- Example 2: Sample with deletions ---
    print(f"\n{'=' * 65}")
    print("Sample with Deletions")
    print(f"{'=' * 65}")

    ref2 = "ATCGATCGATCGATCG"
    sam2 = "ATCGTCGTCG"

    print(f"\nReference: {ref2}")
    print(f"Sample:    {sam2}")

    aln_r2, aln_s2 = global_align(ref2, sam2)
    print(f"\nAlignment:")
    print(f"  Ref:    {aln_r2}")
    print(f"  Sample: {aln_s2}")

    vars2 = compare_ref_vs_sample(aln_r2, aln_s2)
    print(f"\n{generate_variant_report(vars2, 'Ref2', 'Sample2')}")

    # --- Example 3: Identical sequences ---
    print(f"\n{'=' * 65}")
    print("Identical Sequences (no variants)")
    print(f"{'=' * 65}")

    ref3 = "ATCGATCGATCG"
    sam3 = "ATCGATCGATCG"

    aln_r3, aln_s3 = global_align(ref3, sam3)
    vars3 = compare_ref_vs_sample(aln_r3, aln_s3)
    print(f"\nReference: {ref3}")
    print(f"Sample:    {sam3}")
    print(f"Variants found: {len(vars3)}")
    print(f"Sequence identity: {identity_between_sequences(aln_r3, aln_s3):.1f}%")
