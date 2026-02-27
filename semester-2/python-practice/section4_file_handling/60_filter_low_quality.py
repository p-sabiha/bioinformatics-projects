"""
Problem 60: Filter Low-Quality Reads

Biological Context:
    Before aligning reads to a reference genome or assembling them de novo,
    it is critical to remove low-quality reads. Poor-quality reads introduce
    errors in variant calling, inflate false-positive rates, and waste
    computational resources. Tools like Trimmomatic and fastp perform this
    filtering routinely.

    Common filtering criteria:
      - Mean Phred quality below a threshold (e.g., Q20)
      - Too many low-quality bases (e.g., >50% bases below Q15)
      - Read length below a minimum after trimming

Task:
    Given FASTQ records, filter out reads whose mean quality is below a
    specified threshold. Also demonstrate filtering by minimum read length
    and maximum percentage of low-quality bases.
"""


def phred_scores(quality_string: str) -> list[int]:
    """Convert Phred+33 quality string to integer scores."""
    return [ord(ch) - 33 for ch in quality_string]


def filter_by_mean_quality(
    records: list[dict[str, str]],
    min_mean_quality: float = 20.0,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """
    Filter FASTQ records by mean Phred quality score.

    Args:
        records: List of dicts with 'id', 'sequence', 'quality' keys.
        min_mean_quality: Minimum acceptable mean quality (default Q20).

    Returns:
        Tuple of (passed_records, failed_records).
    """
    passed: list[dict[str, str]] = []
    failed: list[dict[str, str]] = []

    for rec in records:
        scores = phred_scores(rec["quality"])
        mean_q = sum(scores) / len(scores) if scores else 0
        if mean_q >= min_mean_quality:
            passed.append(rec)
        else:
            failed.append(rec)

    return passed, failed


def filter_by_low_quality_pct(
    records: list[dict[str, str]],
    quality_threshold: int = 15,
    max_low_quality_pct: float = 50.0,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """
    Filter reads where too many bases fall below a quality threshold.

    Args:
        records: FASTQ records.
        quality_threshold: Bases below this score are considered low quality.
        max_low_quality_pct: Maximum allowed percentage of low-quality bases.

    Returns:
        Tuple of (passed, failed).
    """
    passed: list[dict[str, str]] = []
    failed: list[dict[str, str]] = []

    for rec in records:
        scores = phred_scores(rec["quality"])
        if not scores:
            failed.append(rec)
            continue
        low_count = sum(1 for s in scores if s < quality_threshold)
        low_pct = (low_count / len(scores)) * 100
        if low_pct <= max_low_quality_pct:
            passed.append(rec)
        else:
            failed.append(rec)

    return passed, failed


def filter_by_length(
    records: list[dict[str, str]],
    min_length: int = 50,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """
    Filter reads shorter than a minimum length.

    Args:
        records: FASTQ records.
        min_length: Minimum acceptable read length in bases.

    Returns:
        Tuple of (passed, failed).
    """
    passed = [r for r in records if len(r["sequence"]) >= min_length]
    failed = [r for r in records if len(r["sequence"]) < min_length]
    return passed, failed


if __name__ == "__main__":
    # --- Sample FASTQ records with varying quality ---
    sample_records = [
        {
            "id": "read_1_highQ",
            "sequence": "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG",
            "quality": "IIIIIIIIIHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAA@@",
        },
        {
            "id": "read_2_mediumQ",
            "sequence": "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA",
            "quality": "BBBBBBCCCCDDDDEEEEFFFFGGGGHHHHIIIIBBBBCCCCDDDDEEEEFFFFGGGGHH",
        },
        {
            "id": "read_3_lowQ",
            "sequence": "NNNNNATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC",
            "quality": "!!!!!!!!!#####$$$$%%%%%&&&&&'''((())***+++,,,---...///000111@@",
        },
        {
            "id": "read_4_veryLowQ",
            "sequence": "NNNNNNNNNNNNNNNNNNNNNNATCGATCGATCGATCGATCGATCGATCGATCGATCNNNN",
            "quality": "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!#####$$$$$%%%%%&&&&&'''((((",
        },
        {
            "id": "read_5_short",
            "sequence": "ATCGATCGATCGATCGATCG",
            "quality": "IIIIIIIIIHHHHHHHHGGG",
        },
        {
            "id": "read_6_goodQ",
            "sequence": "CTTGAAGGCTAATTCAGTGCTCAGCATCGATCGAATCGATCGATCGATCGATCGATCGAC",
            "quality": "IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAA@@",
        },
    ]

    print("=" * 60)
    print("Quality Filtering Demo")
    print("=" * 60)

    # Show input summary
    print(f"\nInput: {len(sample_records)} reads")
    for rec in sample_records:
        scores = phred_scores(rec["quality"])
        mean_q = sum(scores) / len(scores) if scores else 0
        print(f"  {rec['id']:20s}  len={len(rec['sequence']):3d}  meanQ={mean_q:.1f}")

    # Filter 1: Mean quality >= 20
    print("\n--- Filter: Mean quality >= Q20 ---")
    passed, failed = filter_by_mean_quality(sample_records, min_mean_quality=20)
    print(f"  Passed: {len(passed)}, Failed: {len(failed)}")
    for r in passed:
        print(f"    PASS: {r['id']}")
    for r in failed:
        print(f"    FAIL: {r['id']}")

    # Filter 2: Max 50% low-quality bases (below Q15)
    print("\n--- Filter: Max 50% bases below Q15 ---")
    passed2, failed2 = filter_by_low_quality_pct(
        sample_records, quality_threshold=15, max_low_quality_pct=50.0
    )
    print(f"  Passed: {len(passed2)}, Failed: {len(failed2)}")
    for r in passed2:
        print(f"    PASS: {r['id']}")
    for r in failed2:
        print(f"    FAIL: {r['id']}")

    # Filter 3: Minimum length 50
    print("\n--- Filter: Minimum length 50 bp ---")
    passed3, failed3 = filter_by_length(sample_records, min_length=50)
    print(f"  Passed: {len(passed3)}, Failed: {len(failed3)}")
    for r in passed3:
        print(f"    PASS: {r['id']}")
    for r in failed3:
        print(f"    FAIL: {r['id']}")

    # Combined filtering pipeline
    print("\n--- Combined pipeline: length>=50, meanQ>=20, <50% below Q15 ---")
    step1, _ = filter_by_length(sample_records, min_length=50)
    step2, _ = filter_by_mean_quality(step1, min_mean_quality=20)
    step3, _ = filter_by_low_quality_pct(step2, quality_threshold=15, max_low_quality_pct=50)
    print(f"  Final: {len(step3)} reads passed all filters")
    for r in step3:
        print(f"    PASS: {r['id']}")
