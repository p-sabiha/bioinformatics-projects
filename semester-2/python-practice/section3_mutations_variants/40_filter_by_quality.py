"""
Problem 40: Filter Variants by Quality Score

Biological Context:
    Variant calling pipelines assign a quality score (QUAL) to each detected
    variant. This score (typically Phred-scaled) represents the confidence that
    the variant is real and not an artifact of sequencing errors. A QUAL score
    of 30 means a 1-in-1000 chance the call is wrong (99.9% confidence).

    Filtering variants by quality is a fundamental QC step. Low-quality variants
    are often false positives caused by sequencing errors, poor mapping, or
    low coverage.

Task:
    Given a list of variant records with quality scores, filter out variants
    below a specified quality threshold.
"""


def filter_by_quality(
    variants: list[dict], min_quality: float = 30.0
) -> tuple[list[dict], list[dict]]:
    """
    Filter variants by quality score.

    Args:
        variants: List of variant dicts, each must have a 'qual' key.
        min_quality: Minimum quality score to keep (inclusive).

    Returns:
        Tuple of (passed_variants, failed_variants).
    """
    passed = []
    failed = []
    for var in variants:
        if var["qual"] >= min_quality:
            passed.append(var)
        else:
            failed.append(var)
    return passed, failed


def print_variant(var: dict) -> str:
    """Format a single variant for display."""
    return (
        f"  {var['chr']}:{var['pos']}  {var['ref']}>{var['alt']}  "
        f"QUAL={var['qual']:.1f}"
    )


if __name__ == "__main__":
    # --- Sample variant data with quality scores ---
    variants = [
        {"chr": "chr1",  "pos": 12345,  "ref": "A", "alt": "G", "qual": 99.0},
        {"chr": "chr1",  "pos": 23456,  "ref": "C", "alt": "T", "qual": 15.2},
        {"chr": "chr2",  "pos": 34567,  "ref": "G", "alt": "A", "qual": 45.7},
        {"chr": "chr3",  "pos": 45678,  "ref": "T", "alt": "C", "qual": 8.3},
        {"chr": "chr5",  "pos": 56789,  "ref": "A", "alt": "T", "qual": 30.0},
        {"chr": "chr7",  "pos": 67890,  "ref": "C", "alt": "G", "qual": 22.1},
        {"chr": "chr10", "pos": 78901,  "ref": "G", "alt": "T", "qual": 55.5},
        {"chr": "chr12", "pos": 89012,  "ref": "T", "alt": "A", "qual": 3.0},
        {"chr": "chr15", "pos": 90123,  "ref": "A", "alt": "C", "qual": 72.8},
        {"chr": "chr20", "pos": 10234,  "ref": "G", "alt": "A", "qual": 29.9},
    ]

    threshold = 30.0
    print(f"Total variants: {len(variants)}")
    print(f"Quality threshold: >= {threshold}\n")

    passed, failed = filter_by_quality(variants, min_quality=threshold)

    print(f"PASSED ({len(passed)} variants):")
    for v in passed:
        print(print_variant(v))

    print(f"\nFILTERED OUT ({len(failed)} variants):")
    for v in failed:
        print(print_variant(v))

    print(f"\n--- Summary ---")
    print(f"  Passed:   {len(passed)}/{len(variants)} "
          f"({100*len(passed)/len(variants):.1f}%)")
    print(f"  Filtered: {len(failed)}/{len(variants)} "
          f"({100*len(failed)/len(variants):.1f}%)")
