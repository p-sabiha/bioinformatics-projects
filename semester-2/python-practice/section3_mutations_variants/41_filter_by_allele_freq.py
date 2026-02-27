"""
Problem 41: Filter Variants by Allele Frequency Threshold

Biological Context:
    Allele Frequency (AF) represents how common a particular variant allele is
    in a population. It ranges from 0.0 (not observed) to 1.0 (fixed in the
    population).

    Common variants (AF > 0.05 or 5%) are usually benign polymorphisms. Rare
    variants (AF < 0.01 or 1%) are more likely to be disease-causing because
    natural selection tends to remove harmful variants from the gene pool.

    Filtering by AF is a standard step in clinical variant prioritization:
    - Rare variants (AF < 0.01): candidates for rare disease
    - Common variants (AF > 0.05): likely benign
    - Ultra-rare (AF < 0.001): highest priority for novel disease genes

Task:
    Given a list of variants with allele frequencies, filter them by a
    user-defined threshold.
"""


def filter_by_allele_freq(
    variants: list[dict],
    max_af: float = 0.01,
    af_key: str = "af",
) -> tuple[list[dict], list[dict]]:
    """
    Filter variants by allele frequency.

    Keeps variants with AF strictly below max_af (i.e., rare variants).

    Args:
        variants: List of variant dicts with an allele frequency field.
        max_af: Maximum allele frequency threshold. Variants with AF < max_af pass.
        af_key: Key in the variant dict that holds the allele frequency.

    Returns:
        Tuple of (rare_variants, common_variants).
    """
    rare = []
    common = []
    for var in variants:
        if var[af_key] < max_af:
            rare.append(var)
        else:
            common.append(var)
    return rare, common


def classify_af(af: float) -> str:
    """Classify an allele frequency into a human-readable category."""
    if af < 0.001:
        return "ultra-rare"
    elif af < 0.01:
        return "rare"
    elif af < 0.05:
        return "low-frequency"
    else:
        return "common"


if __name__ == "__main__":
    # --- Sample variant data with allele frequencies ---
    variants = [
        {"id": "rs12345", "gene": "BRCA1",  "ref": "A", "alt": "G", "af": 0.32},
        {"id": "rs23456", "gene": "TP53",   "ref": "C", "alt": "T", "af": 0.0005},
        {"id": "rs34567", "gene": "EGFR",   "ref": "G", "alt": "A", "af": 0.008},
        {"id": "rs45678", "gene": "KRAS",   "ref": "T", "alt": "C", "af": 0.0001},
        {"id": "rs56789", "gene": "BRAF",   "ref": "A", "alt": "T", "af": 0.15},
        {"id": "rs67890", "gene": "PIK3CA", "ref": "C", "alt": "G", "af": 0.003},
        {"id": "rs78901", "gene": "PTEN",   "ref": "G", "alt": "T", "af": 0.0002},
        {"id": "rs89012", "gene": "MYC",    "ref": "T", "alt": "A", "af": 0.07},
        {"id": "rs90123", "gene": "ALK",    "ref": "A", "alt": "C", "af": 0.0008},
        {"id": "rs10234", "gene": "RET",    "ref": "G", "alt": "A", "af": 0.045},
    ]

    # Show all variants with AF classification
    print("All variants with AF classification:")
    print("-" * 65)
    for v in variants:
        cat = classify_af(v["af"])
        print(f"  {v['id']:10s}  {v['gene']:8s}  "
              f"{v['ref']}>{v['alt']}  AF={v['af']:<8.4f}  [{cat}]")

    # Filter with different thresholds
    for threshold in [0.01, 0.05]:
        rare, common = filter_by_allele_freq(variants, max_af=threshold)
        print(f"\n{'='*50}")
        print(f"Threshold: AF < {threshold} (keep rare variants)")
        print(f"  Rare:   {len(rare)} variants")
        for v in rare:
            print(f"    {v['id']}  {v['gene']:8s}  AF={v['af']:.4f}")
        print(f"  Common: {len(common)} variants (filtered out)")
