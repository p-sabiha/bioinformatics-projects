"""
Problem 59: Calculate Average Quality Score from FASTQ

Biological Context:
    Sequencing quality scores (Phred scores) encode the probability of a base
    call being wrong. In Illumina FASTQ files, each ASCII character in the
    quality string represents a Phred+33 encoded score:

        Phred score = ord(character) - 33

    The Phred score Q relates to error probability P by:
        P = 10^(-Q/10)

    Common thresholds:
        Q20 = 1 in 100 error rate  (99% accuracy)
        Q30 = 1 in 1000 error rate (99.9% accuracy)
        Q40 = 1 in 10000 error rate (99.99% accuracy)

    Calculating per-read and per-dataset average quality is essential for
    quality control before downstream analysis (alignment, variant calling).

Task:
    Given FASTQ quality strings, compute per-read and overall average Phred
    quality scores. Also compute the proportion of bases above Q20 and Q30.
"""


def phred_scores(quality_string: str) -> list[int]:
    """Convert a Phred+33 encoded quality string to a list of integer scores."""
    return [ord(ch) - 33 for ch in quality_string]


def average_quality(quality_string: str) -> float:
    """
    Calculate the arithmetic mean Phred quality score for a single read.

    Args:
        quality_string: Phred+33 encoded ASCII quality string.

    Returns:
        Mean quality score as a float.
    """
    scores = phred_scores(quality_string)
    if not scores:
        return 0.0
    return sum(scores) / len(scores)


def quality_stats(quality_string: str) -> dict:
    """
    Compute detailed quality statistics for a single read.

    Returns dict with: mean, min, max, pct_above_q20, pct_above_q30.
    """
    scores = phred_scores(quality_string)
    n = len(scores)
    if n == 0:
        return {"mean": 0, "min": 0, "max": 0, "pct_above_q20": 0, "pct_above_q30": 0}

    above_q20 = sum(1 for s in scores if s >= 20)
    above_q30 = sum(1 for s in scores if s >= 30)

    return {
        "mean": sum(scores) / n,
        "min": min(scores),
        "max": max(scores),
        "pct_above_q20": (above_q20 / n) * 100,
        "pct_above_q30": (above_q30 / n) * 100,
    }


def dataset_average_quality(quality_strings: list[str]) -> dict:
    """
    Compute quality statistics across all reads in a dataset.

    Args:
        quality_strings: List of Phred+33 quality strings (one per read).

    Returns:
        Dict with overall_mean, per_read_means, total_bases, pct_above_q20,
        pct_above_q30.
    """
    all_scores: list[int] = []
    per_read_means: list[float] = []

    for qs in quality_strings:
        scores = phred_scores(qs)
        all_scores.extend(scores)
        if scores:
            per_read_means.append(sum(scores) / len(scores))

    n = len(all_scores)
    if n == 0:
        return {
            "overall_mean": 0, "per_read_means": [],
            "total_bases": 0, "pct_above_q20": 0, "pct_above_q30": 0,
        }

    return {
        "overall_mean": sum(all_scores) / n,
        "per_read_means": per_read_means,
        "total_bases": n,
        "pct_above_q20": sum(1 for s in all_scores if s >= 20) / n * 100,
        "pct_above_q30": sum(1 for s in all_scores if s >= 30) / n * 100,
    }


if __name__ == "__main__":
    # --- Sample FASTQ quality strings ---
    sample_reads = [
        {
            "id": "read_1 (high quality Illumina)",
            "quality": "IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBB",
        },
        {
            "id": "read_2 (mixed quality)",
            "quality": "!''*((((***+))%%%++)(%%%%).1***-+*''))**55CCF>>>>>>CCC",
        },
        {
            "id": "read_3 (moderate quality)",
            "quality": "BBBBBBBCCCCDDDDEEEEFFFFGGGGHHHHIIIIBBBBBCCCCDDDDEEEE!!",
        },
        {
            "id": "read_4 (low quality, many N-calls)",
            "quality": "!!!!!!!!!!!!!!!#####$$$$$%%%%%&&&&&'''(((()))***+++,,,.",
        },
    ]

    print("=" * 60)
    print("FASTQ Quality Score Analysis")
    print("=" * 60)

    # Per-read stats
    quality_strings = []
    for read in sample_reads:
        qs = read["quality"]
        quality_strings.append(qs)
        stats = quality_stats(qs)
        print(f"\n{read['id']}:")
        print(f"  Length      : {len(qs)} bases")
        print(f"  Mean Phred  : {stats['mean']:.1f}")
        print(f"  Min / Max   : {stats['min']} / {stats['max']}")
        print(f"  %% >= Q20   : {stats['pct_above_q20']:.1f}%")
        print(f"  %% >= Q30   : {stats['pct_above_q30']:.1f}%")

    # Dataset-wide stats
    ds = dataset_average_quality(quality_strings)
    print("\n" + "=" * 60)
    print("Dataset Summary")
    print("=" * 60)
    print(f"  Total reads        : {len(quality_strings)}")
    print(f"  Total bases        : {ds['total_bases']}")
    print(f"  Overall mean Phred : {ds['overall_mean']:.1f}")
    print(f"  %% bases >= Q20    : {ds['pct_above_q20']:.1f}%")
    print(f"  %% bases >= Q30    : {ds['pct_above_q30']:.1f}%")

    # Phred score reference table
    print("\n--- Phred Score Reference ---")
    for q in [10, 20, 30, 40]:
        error_rate = 10 ** (-q / 10)
        accuracy = (1 - error_rate) * 100
        print(f"  Q{q}: error = 1 in {int(1/error_rate):,}, accuracy = {accuracy:.2f}%")
