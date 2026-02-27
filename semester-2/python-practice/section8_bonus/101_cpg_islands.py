"""
Problem 101: Identify CpG Islands in DNA Using Sliding Window

CpG islands are regions of DNA with high CG dinucleotide frequency.
They are found near gene promoters and are important in gene regulation
and epigenetics. A region is typically called a CpG island if:
  - Length >= 200 bp
  - GC content >= 50%
  - Observed/Expected CpG ratio >= 0.6

Uses sliding window to scan a genome for candidate CpG islands.
"""


def observed_expected_cpg(sequence: str) -> float:
    """Calculate the observed/expected CpG ratio.

    Observed CpG = count of 'CG' dinucleotides
    Expected CpG = (count_C * count_G) / length
    Ratio = Observed / Expected

    Args:
        sequence: DNA string.

    Returns:
        Observed/expected CpG ratio (0.0 if undefined).
    """
    seq = sequence.upper()
    n = len(seq)
    if n < 2:
        return 0.0

    count_c = seq.count("C")
    count_g = seq.count("G")
    observed_cpg = sum(1 for i in range(n - 1) if seq[i:i + 2] == "CG")

    expected_cpg = (count_c * count_g) / n if n > 0 else 0
    if expected_cpg == 0:
        return 0.0
    return observed_cpg / expected_cpg


def gc_content(sequence: str) -> float:
    """Calculate GC content as a fraction.

    Args:
        sequence: DNA string.

    Returns:
        GC fraction (0.0 to 1.0).
    """
    seq = sequence.upper()
    if not seq:
        return 0.0
    return sum(1 for b in seq if b in "GC") / len(seq)


def find_cpg_islands(
    sequence: str,
    window_size: int = 200,
    step: int = 50,
    min_gc: float = 0.5,
    min_cpg_ratio: float = 0.6,
    min_length: int = 200,
) -> list[dict]:
    """Find CpG islands using a sliding window approach.

    Args:
        sequence: DNA string to scan.
        window_size: Window size in bases.
        step: Step size between windows.
        min_gc: Minimum GC content threshold.
        min_cpg_ratio: Minimum observed/expected CpG ratio.
        min_length: Minimum island length to report.

    Returns:
        List of CpG island dicts with start, end, gc, cpg_ratio.
    """
    seq = sequence.upper()
    candidate_windows: list[tuple[int, int]] = []

    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i:i + window_size]
        gc = gc_content(window)
        cpg_ratio = observed_expected_cpg(window)

        if gc >= min_gc and cpg_ratio >= min_cpg_ratio:
            candidate_windows.append((i, i + window_size))

    # Merge overlapping windows into islands
    islands = merge_intervals(candidate_windows)

    # Filter by minimum length and compute final stats
    result = []
    for start, end in islands:
        island_seq = seq[start:end]
        length = end - start
        if length >= min_length:
            result.append({
                "start": start,
                "end": end,
                "length": length,
                "gc_content": gc_content(island_seq),
                "cpg_ratio": observed_expected_cpg(island_seq),
                "sequence_preview": island_seq[:50] + ("..." if length > 50 else ""),
            })

    return result


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping intervals.

    Args:
        intervals: List of (start, end) tuples.

    Returns:
        List of merged (start, end) tuples.
    """
    if not intervals:
        return []
    sorted_intervals = sorted(intervals)
    merged = [sorted_intervals[0]]
    for start, end in sorted_intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def annotate_cpg_density(
    sequence: str, window_size: int = 100, step: int = 50
) -> list[tuple[int, float]]:
    """Calculate CpG density (CpG dinucleotides per 100 bp) across a sequence.

    Args:
        sequence: DNA string.
        window_size: Window size.
        step: Step size.

    Returns:
        List of (position, cpg_per_100bp) tuples.
    """
    seq = sequence.upper()
    results = []
    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i:i + window_size]
        cpg_count = sum(1 for j in range(len(window) - 1) if window[j:j + 2] == "CG")
        density = cpg_count / window_size * 100
        results.append((i, density))
    return results


if __name__ == "__main__":
    # Construct a sequence with a clear CpG island region
    # AT-rich region + CG-rich island + AT-rich region
    at_region = "AATTAATTAATTAATTAATTAATTAATTAATT" * 8    # 256 bp, AT-rich
    cpg_island = "CGCGACGCGACGATCGCGACGCGATCGCGAC" * 10  # 310 bp, CpG-rich
    at_region2 = "TATATATATATATATATATATATATATATATA" * 8   # 256 bp, AT-rich
    genome = at_region + cpg_island + at_region2

    print("=== CpG Island Detection ===")
    print(f"Genome length: {len(genome)} bp")
    print(f"AT-rich region 1: positions 0-{len(at_region)-1}")
    print(f"CpG island region: positions {len(at_region)}-{len(at_region)+len(cpg_island)-1}")
    print(f"AT-rich region 2: positions {len(at_region)+len(cpg_island)}-{len(genome)-1}")

    # Find CpG islands
    islands = find_cpg_islands(
        genome,
        window_size=200,
        step=25,
        min_gc=0.5,
        min_cpg_ratio=0.6,
        min_length=200,
    )

    print(f"\nCpG islands found: {len(islands)}")
    for island in islands:
        print(f"\n  Island: {island['start']}-{island['end']} ({island['length']} bp)")
        print(f"    GC content: {island['gc_content']:.3f}")
        print(f"    Obs/Exp CpG ratio: {island['cpg_ratio']:.3f}")
        print(f"    Preview: {island['sequence_preview']}")

    # CpG density profile
    print("\n=== CpG Density Profile ===")
    density = annotate_cpg_density(genome, window_size=100, step=100)
    for pos, dens in density:
        bar = "#" * int(dens * 2)
        label = ""
        if len(at_region) <= pos < len(at_region) + len(cpg_island):
            label = " <-- CpG island"
        print(f"  pos {pos:>4}: CpG/100bp={dens:>5.1f}  {bar}{label}")

    # Test O/E ratio on known sequences
    print("\n=== Observed/Expected CpG Tests ===")
    test_seqs = [
        ("CG-rich", "CGCGCGCGCGCGCGCGCGCG"),
        ("AT-rich", "AATTAATTAATTAATTAATT"),
        ("Random",  "ATGCGATCGATCGATCGATC"),
    ]
    for name, seq in test_seqs:
        gc = gc_content(seq)
        cpg = observed_expected_cpg(seq)
        print(f"  {name:>8}: GC={gc:.2f}, CpG O/E={cpg:.3f}")
