"""
Problem 49: Prioritize Rare Variants (AF < Threshold)

Biological Context:
    In clinical genomics, variant prioritization is the process of ranking
    variants by their likelihood of being disease-causing. One of the most
    powerful filters is allele frequency:

    - Common variants (AF > 5%) are almost never disease-causing for rare
      Mendelian disorders (by definition, rare diseases can't be caused by
      common variants).
    - Rare variants (AF < 1%) are more likely candidates.
    - Ultra-rare / novel variants (AF < 0.01% or absent from databases)
      are the highest priority.

    Databases like gnomAD, 1000 Genomes, and ExAC provide population allele
    frequencies. This script simulates a prioritization pipeline.

Task:
    Given a list of annotated variants with allele frequencies from multiple
    population databases, prioritize rare variants using configurable thresholds.
"""


def prioritize_rare_variants(
    variants: list[dict],
    max_af: float = 0.01,
    af_fields: list[str] | None = None,
) -> tuple[list[dict], list[dict]]:
    """
    Prioritize variants by filtering on allele frequency.

    A variant passes if ALL specified AF fields are below max_af.
    If an AF field is missing or None, it's treated as 0 (novel/absent).

    Args:
        variants: List of variant dicts with AF annotation fields.
        max_af: Maximum allele frequency threshold.
        af_fields: List of AF field names to check. Defaults to ['af_gnomad'].

    Returns:
        Tuple of (prioritized_rare, filtered_common).
    """
    if af_fields is None:
        af_fields = ["af_gnomad"]

    rare = []
    common = []

    for var in variants:
        is_rare = True
        for field in af_fields:
            af_value = var.get(field)
            if af_value is not None and af_value >= max_af:
                is_rare = False
                break
        if is_rare:
            rare.append(var)
        else:
            common.append(var)

    return rare, common


def assign_priority(variant: dict, af_fields: list[str]) -> str:
    """
    Assign a priority tier based on the maximum AF across databases.

    Tiers:
      - NOVEL:      not found in any database (all AFs are None)
      - ULTRA_RARE: max AF < 0.0001 (0.01%)
      - VERY_RARE:  max AF < 0.001  (0.1%)
      - RARE:       max AF < 0.01   (1%)
      - LOW_FREQ:   max AF < 0.05   (5%)
      - COMMON:     max AF >= 0.05
    """
    af_values = [var.get(f) for f in af_fields if var.get(f) is not None
                 for var in [variant]]

    # Collect non-None values
    present_afs = []
    for f in af_fields:
        val = variant.get(f)
        if val is not None:
            present_afs.append(val)

    if not present_afs:
        return "NOVEL"

    max_af = max(present_afs)
    if max_af < 0.0001:
        return "ULTRA_RARE"
    elif max_af < 0.001:
        return "VERY_RARE"
    elif max_af < 0.01:
        return "RARE"
    elif max_af < 0.05:
        return "LOW_FREQ"
    else:
        return "COMMON"


if __name__ == "__main__":
    # --- Sample annotated variant data ---
    af_databases = ["af_gnomad", "af_1kg", "af_exac"]

    variants = [
        {"chr": "chr1", "pos": 10000, "ref": "A", "alt": "G", "gene": "BRCA1",
         "af_gnomad": 0.15, "af_1kg": 0.12, "af_exac": 0.14},
        {"chr": "chr1", "pos": 20000, "ref": "C", "alt": "T", "gene": "TP53",
         "af_gnomad": 0.0003, "af_1kg": 0.0002, "af_exac": 0.0004},
        {"chr": "chr2", "pos": 30000, "ref": "G", "alt": "A", "gene": "EGFR",
         "af_gnomad": None, "af_1kg": None, "af_exac": None},  # Novel!
        {"chr": "chr3", "pos": 40000, "ref": "T", "alt": "C", "gene": "KRAS",
         "af_gnomad": 0.008, "af_1kg": 0.005, "af_exac": 0.007},
        {"chr": "chr5", "pos": 50000, "ref": "A", "alt": "T", "gene": "BRAF",
         "af_gnomad": 0.00005, "af_1kg": None, "af_exac": 0.00003},
        {"chr": "chr7", "pos": 60000, "ref": "C", "alt": "G", "gene": "PIK3CA",
         "af_gnomad": 0.03, "af_1kg": 0.025, "af_exac": 0.028},
        {"chr": "chr10", "pos": 70000, "ref": "G", "alt": "T", "gene": "PTEN",
         "af_gnomad": 0.0008, "af_1kg": 0.001, "af_exac": 0.0009},
        {"chr": "chr12", "pos": 80000, "ref": "T", "alt": "A", "gene": "MYC",
         "af_gnomad": 0.25, "af_1kg": 0.22, "af_exac": 0.23},
    ]

    # Assign priority tiers
    print("=== Variant Prioritization by Allele Frequency ===\n")
    print(f"{'Gene':8s}  {'Pos':>12s}  {'gnomAD':>8s}  {'1KG':>8s}  "
          f"{'ExAC':>8s}  {'Priority'}")
    print("-" * 70)
    for var in variants:
        tier = assign_priority(var, af_databases)
        var["priority"] = tier
        gnomad = f"{var['af_gnomad']:.5f}" if var['af_gnomad'] is not None else "N/A"
        onekg = f"{var['af_1kg']:.5f}" if var['af_1kg'] is not None else "N/A"
        exac = f"{var['af_exac']:.5f}" if var['af_exac'] is not None else "N/A"
        print(f"{var['gene']:8s}  {var['chr']}:{var['pos']:<6d}  "
              f"{gnomad:>8s}  {onekg:>8s}  {exac:>8s}  {tier}")

    # Filter at 1% threshold
    threshold = 0.01
    rare, common = prioritize_rare_variants(variants, max_af=threshold,
                                            af_fields=af_databases)

    print(f"\n--- Filtering at AF < {threshold} (1%) ---")
    print(f"  Rare (prioritized): {len(rare)} variants")
    for v in rare:
        print(f"    {v['gene']:8s} {v['chr']}:{v['pos']}  [{v['priority']}]")

    print(f"  Common (filtered):  {len(common)} variants")
    for v in common:
        print(f"    {v['gene']:8s} {v['chr']}:{v['pos']}  [{v['priority']}]")
