"""
Problem 53: Remove Low-Confidence Variants Based on Multiple Filters

Biological Context:
    In real-world variant calling, a single quality metric is rarely sufficient
    to filter false positives. Multiple filters are applied in combination:

    1. QUAL score: overall variant quality (Phred-scaled)
    2. Read depth (DP): too low = unreliable, too high = possible duplication
    3. Allele frequency (AF): the fraction of reads supporting the variant
    4. Mapping quality (MQ): quality of read alignment
    5. Strand bias (SB): variants seen on only one strand may be artifacts
    6. Base quality (BQ): quality of the bases supporting the variant

    GATK's "hard filtering" recommendations for SNPs:
      - QUAL >= 30
      - DP >= 10
      - MQ >= 40
      - Strand bias filters

    Variants failing any filter are marked or removed.

Task:
    Apply multiple configurable quality filters to a variant list and
    report which filters each variant passes or fails.
"""


# Default filter thresholds (based on GATK hard-filtering recommendations)
DEFAULT_FILTERS = {
    "min_qual": 30.0,      # Minimum QUAL score
    "min_dp": 10,          # Minimum read depth
    "max_dp": 500,         # Maximum read depth (avoid duplications)
    "min_mq": 40.0,        # Minimum mapping quality
    "min_af": 0.15,        # Minimum allele frequency in the sample
    "max_strand_bias": 0.6, # Maximum fraction of reads on one strand
}


def apply_filters(
    variant: dict,
    filters: dict | None = None,
) -> dict:
    """
    Apply multiple quality filters to a single variant.

    Args:
        variant: Variant dict with quality metrics.
        filters: Dict of filter thresholds. Uses DEFAULT_FILTERS if None.

    Returns:
        Dict with keys:
            - 'variant': the original variant
            - 'passed': True if all filters passed
            - 'filter_results': dict mapping filter name to pass/fail
            - 'failed_filters': list of filter names that failed
    """
    if filters is None:
        filters = DEFAULT_FILTERS

    results: dict[str, bool] = {}

    # QUAL filter
    if "min_qual" in filters:
        results["QUAL"] = variant.get("qual", 0) >= filters["min_qual"]

    # Read depth filters
    dp = variant.get("dp", 0)
    if "min_dp" in filters:
        results["MIN_DP"] = dp >= filters["min_dp"]
    if "max_dp" in filters:
        results["MAX_DP"] = dp <= filters["max_dp"]

    # Mapping quality
    if "min_mq" in filters:
        results["MQ"] = variant.get("mq", 0) >= filters["min_mq"]

    # Allele frequency in sample
    if "min_af" in filters:
        results["AF"] = variant.get("af", 0) >= filters["min_af"]

    # Strand bias
    if "max_strand_bias" in filters and "strand_bias" in variant:
        results["STRAND_BIAS"] = variant["strand_bias"] <= filters["max_strand_bias"]

    failed = [name for name, passed in results.items() if not passed]
    all_passed = len(failed) == 0

    return {
        "variant": variant,
        "passed": all_passed,
        "filter_results": results,
        "failed_filters": failed,
    }


def filter_variants(
    variants: list[dict],
    filters: dict | None = None,
) -> tuple[list[dict], list[dict]]:
    """
    Apply filters to a list of variants.

    Args:
        variants: List of variant dicts.
        filters: Filter thresholds dict.

    Returns:
        Tuple of (passed_variants_with_results, failed_variants_with_results).
    """
    passed = []
    failed = []

    for var in variants:
        result = apply_filters(var, filters)
        if result["passed"]:
            passed.append(result)
        else:
            failed.append(result)

    return passed, failed


if __name__ == "__main__":
    # --- Sample variant data with multiple quality metrics ---
    variants = [
        {"chr": "chr1", "pos": 10000, "ref": "A", "alt": "G",
         "qual": 99.0, "dp": 50, "mq": 60.0, "af": 0.48, "strand_bias": 0.52},
        {"chr": "chr1", "pos": 20000, "ref": "C", "alt": "T",
         "qual": 15.0, "dp": 8, "mq": 55.0, "af": 0.30, "strand_bias": 0.50},
        {"chr": "chr2", "pos": 30000, "ref": "G", "alt": "A",
         "qual": 45.0, "dp": 25, "mq": 35.0, "af": 0.22, "strand_bias": 0.48},
        {"chr": "chr3", "pos": 40000, "ref": "T", "alt": "C",
         "qual": 88.0, "dp": 600, "mq": 59.0, "af": 0.45, "strand_bias": 0.51},
        {"chr": "chr5", "pos": 50000, "ref": "A", "alt": "T",
         "qual": 35.0, "dp": 30, "mq": 58.0, "af": 0.10, "strand_bias": 0.90},
        {"chr": "chr7", "pos": 60000, "ref": "C", "alt": "G",
         "qual": 72.0, "dp": 42, "mq": 60.0, "af": 0.35, "strand_bias": 0.55},
        {"chr": "chr10", "pos": 70000, "ref": "G", "alt": "T",
         "qual": 5.0, "dp": 3, "mq": 20.0, "af": 0.05, "strand_bias": 0.80},
        {"chr": "chr12", "pos": 80000, "ref": "T", "alt": "A",
         "qual": 55.0, "dp": 38, "mq": 55.0, "af": 0.40, "strand_bias": 0.49},
    ]

    print("=== Multi-Filter Variant QC ===\n")

    print("Filter thresholds:")
    for name, value in DEFAULT_FILTERS.items():
        print(f"  {name}: {value}")
    print()

    passed, failed = filter_variants(variants)

    print(f"Results: {len(passed)} PASS, {len(failed)} FAIL\n")

    # Show detailed results
    print("--- PASSED variants ---")
    for result in passed:
        v = result["variant"]
        print(f"  {v['chr']}:{v['pos']}  {v['ref']}>{v['alt']}  "
              f"QUAL={v['qual']} DP={v['dp']} MQ={v['mq']} AF={v['af']}")

    print(f"\n--- FAILED variants (with reasons) ---")
    for result in failed:
        v = result["variant"]
        reasons = ", ".join(result["failed_filters"])
        print(f"  {v['chr']}:{v['pos']}  {v['ref']}>{v['alt']}  "
              f"QUAL={v['qual']} DP={v['dp']} MQ={v['mq']} AF={v['af']}")
        print(f"    Failed: {reasons}")

    # Summary of which filters catch the most variants
    print(f"\n--- Filter effectiveness ---")
    filter_fail_counts: dict[str, int] = {}
    for result in failed:
        for f in result["failed_filters"]:
            filter_fail_counts[f] = filter_fail_counts.get(f, 0) + 1
    for fname, count in sorted(filter_fail_counts.items(),
                                key=lambda x: x[1], reverse=True):
        print(f"  {fname:12s}: caught {count} variant(s)")
