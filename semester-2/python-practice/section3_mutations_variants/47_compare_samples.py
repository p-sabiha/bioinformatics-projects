"""
Problem 47: Compare Variants Between Two Samples

Biological Context:
    Comparing variants between samples is fundamental in many analyses:
      - Tumor vs Normal: find somatic mutations (present only in tumor)
      - Parent vs Child: find de novo mutations
      - Case vs Control: find disease-associated variants
      - Replicate comparison: assess concordance and reproducibility

    A variant is typically identified by its chromosome, position, reference
    allele, and alternate allele (CHROM:POS:REF:ALT).

Task:
    Given variant lists from two samples, find variants that are:
      - Shared between both samples
      - Unique to sample 1
      - Unique to sample 2
"""


def variant_key(variant: dict) -> str:
    """
    Create a unique key for a variant to enable set-based comparison.

    A variant is uniquely identified by CHROM:POS:REF:ALT.

    Args:
        variant: Dict with 'chr', 'pos', 'ref', 'alt' keys.

    Returns:
        String key like 'chr1:12345:A:G'.
    """
    return f"{variant['chr']}:{variant['pos']}:{variant['ref']}:{variant['alt']}"


def compare_samples(
    sample1: list[dict], sample2: list[dict]
) -> dict[str, list[dict]]:
    """
    Compare two sets of variants and categorize them.

    Args:
        sample1: List of variant dicts for sample 1.
        sample2: List of variant dicts for sample 2.

    Returns:
        Dict with keys:
            - 'shared': variants present in both samples
            - 'unique_to_sample1': variants only in sample 1
            - 'unique_to_sample2': variants only in sample 2
    """
    # Build key -> variant lookup
    s1_map = {variant_key(v): v for v in sample1}
    s2_map = {variant_key(v): v for v in sample2}

    s1_keys = set(s1_map.keys())
    s2_keys = set(s2_map.keys())

    shared_keys = s1_keys & s2_keys
    unique_s1_keys = s1_keys - s2_keys
    unique_s2_keys = s2_keys - s1_keys

    return {
        "shared": [s1_map[k] for k in sorted(shared_keys)],
        "unique_to_sample1": [s1_map[k] for k in sorted(unique_s1_keys)],
        "unique_to_sample2": [s2_map[k] for k in sorted(unique_s2_keys)],
    }


def concordance_rate(
    sample1: list[dict], sample2: list[dict]
) -> float:
    """
    Calculate the concordance rate between two samples.

    Concordance = shared / union of all variants.

    Args:
        sample1: List of variant dicts for sample 1.
        sample2: List of variant dicts for sample 2.

    Returns:
        Concordance rate between 0.0 and 1.0.
    """
    s1_keys = {variant_key(v) for v in sample1}
    s2_keys = {variant_key(v) for v in sample2}
    union = s1_keys | s2_keys
    if not union:
        return 1.0
    intersection = s1_keys & s2_keys
    return len(intersection) / len(union)


if __name__ == "__main__":
    # --- Sample data: Tumor vs Normal (simplified) ---
    normal_variants = [
        {"chr": "chr1", "pos": 10000, "ref": "A", "alt": "G"},
        {"chr": "chr1", "pos": 20000, "ref": "C", "alt": "T"},
        {"chr": "chr2", "pos": 30000, "ref": "G", "alt": "A"},
        {"chr": "chr3", "pos": 40000, "ref": "T", "alt": "C"},
        {"chr": "chr5", "pos": 50000, "ref": "A", "alt": "T"},
        {"chr": "chr7", "pos": 60000, "ref": "C", "alt": "G"},
    ]

    tumor_variants = [
        {"chr": "chr1", "pos": 10000, "ref": "A", "alt": "G"},  # shared
        {"chr": "chr1", "pos": 20000, "ref": "C", "alt": "T"},  # shared
        {"chr": "chr2", "pos": 30000, "ref": "G", "alt": "A"},  # shared
        {"chr": "chr3", "pos": 40000, "ref": "T", "alt": "C"},  # shared
        {"chr": "chr5", "pos": 55000, "ref": "G", "alt": "T"},  # tumor-only (somatic?)
        {"chr": "chr7", "pos": 60000, "ref": "C", "alt": "G"},  # shared
        {"chr": "chr10", "pos": 70000, "ref": "A", "alt": "C"}, # tumor-only (somatic?)
        {"chr": "chr12", "pos": 80000, "ref": "T", "alt": "G"}, # tumor-only (somatic?)
    ]

    print("=== Tumor vs Normal Comparison ===\n")
    print(f"Normal sample variants: {len(normal_variants)}")
    print(f"Tumor sample variants:  {len(tumor_variants)}\n")

    result = compare_samples(normal_variants, tumor_variants)

    print(f"Shared (germline) variants: {len(result['shared'])}")
    for v in result["shared"]:
        print(f"  {v['chr']}:{v['pos']}  {v['ref']}>{v['alt']}")

    print(f"\nUnique to Normal: {len(result['unique_to_sample1'])}")
    for v in result["unique_to_sample1"]:
        print(f"  {v['chr']}:{v['pos']}  {v['ref']}>{v['alt']}  (lost in tumor?)")

    print(f"\nUnique to Tumor (potential somatic): {len(result['unique_to_sample2'])}")
    for v in result["unique_to_sample2"]:
        print(f"  {v['chr']}:{v['pos']}  {v['ref']}>{v['alt']}  ** SOMATIC CANDIDATE **")

    conc = concordance_rate(normal_variants, tumor_variants)
    print(f"\nConcordance rate: {conc:.2%}")
