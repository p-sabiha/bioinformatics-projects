"""
Problem 98: End-to-End FASTQ -> Variants -> Summary

A simplified pipeline that demonstrates the full workflow:
  1. Read FASTQ reads
  2. Quality-filter reads
  3. Align reads to a reference (simplified matching)
  4. Call variants (find mismatches)
  5. Generate a summary

This is a conceptual/educational implementation -- real pipelines use
BWA, GATK, etc., but the logic flow is the same.
"""

from collections import defaultdict
from typing import Generator


# ---------------------------------------------------------------------------
# Step 1: FASTQ reading (simulated)
# ---------------------------------------------------------------------------

def generate_fastq_reads(
    reference: str, n_reads: int = 50, read_length: int = 30, error_rate: float = 0.02
) -> list[dict]:
    """Simulate FASTQ reads from a reference with random errors.

    Args:
        reference: Reference DNA sequence.
        n_reads: Number of reads to generate.
        read_length: Length of each read.
        error_rate: Per-base error probability.

    Returns:
        List of read dicts with 'id', 'sequence', 'quality', 'true_start'.
    """
    import random
    reads = []
    bases = "ACGT"
    ref = reference.upper()

    for i in range(n_reads):
        # Random start position
        max_start = len(ref) - read_length
        if max_start < 0:
            continue
        start = random.randint(0, max_start)
        read_seq = list(ref[start:start + read_length])

        # Introduce errors
        for j in range(len(read_seq)):
            if random.random() < error_rate:
                original = read_seq[j]
                alternatives = [b for b in bases if b != original]
                read_seq[j] = random.choice(alternatives)

        # Quality scores (simulated -- higher = better)
        quality = "".join(
            chr(random.randint(33 + 20, 33 + 40)) for _ in range(read_length)
        )

        reads.append({
            "id": f"read_{i:04d}",
            "sequence": "".join(read_seq),
            "quality": quality,
            "true_start": start,  # ground truth for validation
        })

    return reads


# ---------------------------------------------------------------------------
# Step 2: Quality filtering
# ---------------------------------------------------------------------------

def phred_score(char: str) -> int:
    """Convert ASCII quality character to Phred score."""
    return ord(char) - 33


def mean_quality(quality_str: str) -> float:
    """Calculate mean Phred quality of a read."""
    if not quality_str:
        return 0.0
    return sum(phred_score(c) for c in quality_str) / len(quality_str)


def filter_reads(
    reads: list[dict], min_mean_quality: float = 25.0, min_length: int = 20
) -> list[dict]:
    """Filter reads by quality and length.

    Args:
        reads: List of read dicts.
        min_mean_quality: Minimum average Phred quality.
        min_length: Minimum read length.

    Returns:
        Filtered reads.
    """
    filtered = []
    for read in reads:
        if len(read["sequence"]) < min_length:
            continue
        if mean_quality(read["quality"]) < min_mean_quality:
            continue
        filtered.append(read)
    return filtered


# ---------------------------------------------------------------------------
# Step 3: Alignment (simplified exact/near-match)
# ---------------------------------------------------------------------------

def align_read(
    read_seq: str, reference: str, max_mismatches: int = 3
) -> list[dict]:
    """Find best alignment position of a read against the reference.

    Simple sliding window approach -- finds position with fewest mismatches.

    Args:
        read_seq: Read sequence.
        reference: Reference sequence.
        max_mismatches: Maximum allowed mismatches.

    Returns:
        List of alignment dicts (usually 1 best hit or empty).
    """
    best_pos = -1
    best_mismatches = len(read_seq) + 1
    ref = reference.upper()
    read = read_seq.upper()

    for i in range(len(ref) - len(read) + 1):
        mismatches = sum(
            1 for j in range(len(read)) if read[j] != ref[i + j]
        )
        if mismatches < best_mismatches:
            best_mismatches = mismatches
            best_pos = i

    if best_pos >= 0 and best_mismatches <= max_mismatches:
        return [{
            "position": best_pos,
            "mismatches": best_mismatches,
            "cigar": f"{len(read)}M",  # simplified
        }]
    return []


def align_all_reads(
    reads: list[dict], reference: str
) -> list[dict]:
    """Align all reads to the reference.

    Args:
        reads: List of read dicts.
        reference: Reference sequence.

    Returns:
        List of aligned read dicts (with alignment info added).
    """
    aligned = []
    for read in reads:
        alignments = align_read(read["sequence"], reference)
        if alignments:
            read_aligned = dict(read)
            read_aligned["align_pos"] = alignments[0]["position"]
            read_aligned["align_mismatches"] = alignments[0]["mismatches"]
            aligned.append(read_aligned)
    return aligned


# ---------------------------------------------------------------------------
# Step 4: Variant calling
# ---------------------------------------------------------------------------

def call_variants(
    aligned_reads: list[dict],
    reference: str,
    min_depth: int = 3,
    min_alt_fraction: float = 0.2,
) -> list[dict]:
    """Call variants from aligned reads.

    At each position, count ref vs alt bases. If alt fraction exceeds
    threshold with sufficient depth, call a variant.

    Args:
        aligned_reads: List of aligned read dicts.
        reference: Reference sequence.
        min_depth: Minimum coverage to call a variant.
        min_alt_fraction: Minimum alt allele fraction.

    Returns:
        List of variant dicts.
    """
    ref = reference.upper()

    # Build pileup: position -> {base: count}
    pileup: dict[int, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for read in aligned_reads:
        pos = read["align_pos"]
        seq = read["sequence"].upper()
        for j, base in enumerate(seq):
            pileup[pos + j][base] += 1

    # Call variants
    variants = []
    for pos in sorted(pileup.keys()):
        if pos >= len(ref):
            continue
        ref_base = ref[pos]
        base_counts = pileup[pos]
        total_depth = sum(base_counts.values())

        if total_depth < min_depth:
            continue

        for alt_base, alt_count in base_counts.items():
            if alt_base == ref_base:
                continue
            alt_fraction = alt_count / total_depth
            if alt_fraction >= min_alt_fraction:
                variants.append({
                    "pos": pos,
                    "ref": ref_base,
                    "alt": alt_base,
                    "depth": total_depth,
                    "alt_count": alt_count,
                    "alt_fraction": alt_fraction,
                })

    return variants


# ---------------------------------------------------------------------------
# Step 5: Summary report
# ---------------------------------------------------------------------------

def generate_summary(
    total_reads: int,
    filtered_reads: int,
    aligned_reads: int,
    variants: list[dict],
    reference_length: int,
) -> str:
    """Generate a pipeline summary.

    Args:
        total_reads: Number of input reads.
        filtered_reads: Reads passing QC.
        aligned_reads: Reads that aligned.
        variants: Called variants.
        reference_length: Length of reference.

    Returns:
        Summary report string.
    """
    lines = []
    lines.append("=" * 55)
    lines.append("FASTQ-to-VARIANTS PIPELINE SUMMARY")
    lines.append("=" * 55)
    lines.append(f"Reference length:    {reference_length} bp")
    lines.append(f"Total reads:         {total_reads}")
    lines.append(f"After QC filter:     {filtered_reads} ({filtered_reads/total_reads*100:.1f}%)")
    lines.append(f"Aligned:             {aligned_reads} ({aligned_reads/filtered_reads*100:.1f}% of filtered)")
    lines.append(f"Variants called:     {len(variants)}")

    if variants:
        lines.append("\nVariant details:")
        for v in variants:
            lines.append(
                f"  pos {v['pos']:>4}: {v['ref']}>{v['alt']}  "
                f"depth={v['depth']:>3}  alt_count={v['alt_count']:>2}  "
                f"AF={v['alt_fraction']:.2f}"
            )

    # Transition/Transversion ratio
    transitions = {"AG", "GA", "CT", "TC"}
    ti_count = sum(1 for v in variants if v["ref"] + v["alt"] in transitions)
    tv_count = len(variants) - ti_count
    if tv_count > 0:
        lines.append(f"\nTi/Tv ratio: {ti_count}/{tv_count} = {ti_count/tv_count:.2f}")

    lines.append("=" * 55)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Full pipeline
# ---------------------------------------------------------------------------

def run_pipeline(reference: str, n_reads: int = 100, seed: int = 42) -> str:
    """Run the complete FASTQ -> Variants pipeline.

    Args:
        reference: Reference DNA sequence.
        n_reads: Number of reads to simulate.
        seed: Random seed for reproducibility.

    Returns:
        Summary report string.
    """
    import random
    random.seed(seed)

    print("Step 1: Generating simulated FASTQ reads...")
    reads = generate_fastq_reads(reference, n_reads=n_reads, read_length=30, error_rate=0.03)
    print(f"  Generated {len(reads)} reads")

    print("Step 2: Quality filtering...")
    qc_reads = filter_reads(reads, min_mean_quality=20.0)
    print(f"  {len(qc_reads)} reads passed QC")

    print("Step 3: Aligning to reference...")
    aligned = align_all_reads(qc_reads, reference)
    print(f"  {len(aligned)} reads aligned")

    print("Step 4: Calling variants...")
    variants = call_variants(aligned, reference, min_depth=3, min_alt_fraction=0.15)
    print(f"  {len(variants)} variants called")

    print("Step 5: Generating summary...")
    summary = generate_summary(
        total_reads=len(reads),
        filtered_reads=len(qc_reads),
        aligned_reads=len(aligned),
        variants=variants,
        reference_length=len(reference),
    )

    return summary


if __name__ == "__main__":
    # A short reference sequence (simulating a gene region)
    reference = (
        "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
        "AATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAATTCCGGAA"
        "GCGCATATGCGCATATGCGCATATGCGCATATGCGCATATGCGCATATGC"
    )

    print("=== End-to-End FASTQ -> Variants Pipeline ===")
    print(f"Reference: {reference[:50]}... ({len(reference)} bp)\n")

    report = run_pipeline(reference, n_reads=200, seed=42)
    print(f"\n{report}")
