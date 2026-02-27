"""
Problem 115: Detect Structural Variant Breakpoints

Structural variants (SVs) are large genomic rearrangements:
  - Deletions (DEL): loss of a segment
  - Duplications (DUP): copy of a segment
  - Inversions (INV): reversed orientation of a segment
  - Translocations (TRA): segment moved to another chromosome
  - Insertions (INS): new sequence inserted

SVs are detected by anomalous read pairs, split reads, or
read depth changes. This module implements the logic for
breakpoint detection from simulated alignment signals.
"""

from typing import Optional
from collections import defaultdict


def detect_deletions_by_depth(
    depth_profile: list[int],
    window_size: int = 10,
    min_ratio: float = 0.3,
    min_size: int = 50,
) -> list[dict]:
    """Detect deletions from read depth drops.

    A deletion shows as a region with significantly lower coverage
    compared to flanking regions.

    Args:
        depth_profile: List of coverage values per position.
        window_size: Window for averaging flanking coverage.
        min_ratio: Max ratio of region/flanking to call deletion.
        min_size: Minimum deletion size to report.

    Returns:
        List of deletion dicts with breakpoints.
    """
    n = len(depth_profile)
    if n < min_size + 2 * window_size:
        return []

    deletions = []
    i = window_size

    while i < n - window_size:
        # Calculate local mean depth
        left_mean = sum(depth_profile[i - window_size:i]) / window_size
        if left_mean == 0:
            i += 1
            continue

        # Check if current position starts a depth drop
        if depth_profile[i] / left_mean < min_ratio:
            # Find the end of the low-depth region
            start = i
            while i < n - window_size and depth_profile[i] / left_mean < min_ratio:
                i += 1
            end = i

            if end - start >= min_size:
                right_mean = sum(depth_profile[end:end + window_size]) / window_size
                region_mean = sum(depth_profile[start:end]) / (end - start)

                deletions.append({
                    "type": "DEL",
                    "start": start,
                    "end": end,
                    "size": end - start,
                    "left_coverage": left_mean,
                    "right_coverage": right_mean,
                    "region_coverage": region_mean,
                    "depth_ratio": region_mean / left_mean if left_mean > 0 else 0,
                })
        i += 1

    return deletions


def detect_duplications_by_depth(
    depth_profile: list[int],
    window_size: int = 10,
    min_ratio: float = 1.7,
    min_size: int = 50,
) -> list[dict]:
    """Detect duplications from read depth increases.

    A duplication shows as a region with ~2x coverage.

    Args:
        depth_profile: Coverage values per position.
        window_size: Flanking window size.
        min_ratio: Minimum region/flanking ratio for duplication.
        min_size: Minimum duplication size.

    Returns:
        List of duplication dicts.
    """
    n = len(depth_profile)
    if n < min_size + 2 * window_size:
        return []

    duplications = []
    i = window_size

    while i < n - window_size:
        left_mean = sum(depth_profile[i - window_size:i]) / window_size
        if left_mean == 0:
            i += 1
            continue

        if depth_profile[i] / left_mean >= min_ratio:
            start = i
            while i < n - window_size and depth_profile[i] / left_mean >= min_ratio:
                i += 1
            end = i

            if end - start >= min_size:
                region_mean = sum(depth_profile[start:end]) / (end - start)
                copy_number = region_mean / left_mean

                duplications.append({
                    "type": "DUP",
                    "start": start,
                    "end": end,
                    "size": end - start,
                    "estimated_copy_number": copy_number,
                    "region_coverage": region_mean,
                    "flanking_coverage": left_mean,
                })
        i += 1

    return duplications


def detect_inversions(
    read_pairs: list[dict],
    min_support: int = 3,
) -> list[dict]:
    """Detect inversions from discordant read pair orientations.

    Normal pairs: forward-reverse (FR). Inversions cause:
    - FF (forward-forward) or RR (reverse-reverse) pairs.

    Args:
        read_pairs: List of read pair dicts with orientation info.
        min_support: Minimum supporting read pairs.

    Returns:
        List of inversion dicts.
    """
    # Group discordant pairs by approximate breakpoint region
    breakpoints: dict[tuple[int, int], int] = defaultdict(int)

    for pair in read_pairs:
        if pair["orientation"] in ("FF", "RR"):
            bp1 = (pair["pos1"] // 100) * 100  # bin to 100bp
            bp2 = (pair["pos2"] // 100) * 100
            key = (min(bp1, bp2), max(bp1, bp2))
            breakpoints[key] += 1

    inversions = []
    for (bp1, bp2), support in sorted(breakpoints.items()):
        if support >= min_support:
            inversions.append({
                "type": "INV",
                "breakpoint1": bp1,
                "breakpoint2": bp2,
                "size": bp2 - bp1,
                "supporting_reads": support,
            })

    return inversions


def detect_translocations(
    read_pairs: list[dict],
    min_support: int = 3,
) -> list[dict]:
    """Detect translocations from inter-chromosomal read pairs.

    Args:
        read_pairs: List of read pair dicts.
        min_support: Minimum supporting read pairs.

    Returns:
        List of translocation dicts.
    """
    breakpoints: dict[tuple, int] = defaultdict(int)

    for pair in read_pairs:
        if pair["chrom1"] != pair["chrom2"]:
            key = (pair["chrom1"], pair["pos1"] // 1000 * 1000,
                   pair["chrom2"], pair["pos2"] // 1000 * 1000)
            breakpoints[key] += 1

    translocations = []
    for (chr1, pos1, chr2, pos2), support in sorted(breakpoints.items()):
        if support >= min_support:
            translocations.append({
                "type": "TRA",
                "chrom1": chr1,
                "breakpoint1": pos1,
                "chrom2": chr2,
                "breakpoint2": pos2,
                "supporting_reads": support,
            })

    return translocations


def classify_sv(sv: dict) -> str:
    """Generate a human-readable description of an SV.

    Args:
        sv: Structural variant dict.

    Returns:
        Description string.
    """
    sv_type = sv["type"]
    if sv_type == "DEL":
        return (f"Deletion at {sv['start']}-{sv['end']} "
                f"({sv['size']}bp, depth ratio={sv['depth_ratio']:.2f})")
    elif sv_type == "DUP":
        return (f"Duplication at {sv['start']}-{sv['end']} "
                f"({sv['size']}bp, CN={sv['estimated_copy_number']:.1f})")
    elif sv_type == "INV":
        return (f"Inversion {sv['breakpoint1']}-{sv['breakpoint2']} "
                f"({sv['size']}bp, {sv['supporting_reads']} reads)")
    elif sv_type == "TRA":
        return (f"Translocation {sv['chrom1']}:{sv['breakpoint1']} <-> "
                f"{sv['chrom2']}:{sv['breakpoint2']} "
                f"({sv['supporting_reads']} reads)")
    return f"Unknown SV: {sv}"


if __name__ == "__main__":
    import random
    random.seed(42)

    print("=== Structural Variant Detection ===\n")

    # --- Deletion detection from depth profile ---
    print("--- Deletion Detection (Depth-Based) ---")
    # Normal depth ~30x, deletion region ~5x
    normal_depth = 30
    depth_profile = [random.randint(25, 35) for _ in range(200)]  # normal
    depth_profile += [random.randint(2, 8) for _ in range(100)]    # deletion
    depth_profile += [random.randint(25, 35) for _ in range(200)]  # normal

    deletions = detect_deletions_by_depth(depth_profile, window_size=20, min_ratio=0.3, min_size=50)
    print(f"Depth profile: {len(depth_profile)} positions")
    print(f"Deletions found: {len(deletions)}")
    for sv in deletions:
        print(f"  {classify_sv(sv)}")

    # --- Duplication detection ---
    print("\n--- Duplication Detection (Depth-Based) ---")
    dup_profile = [random.randint(25, 35) for _ in range(150)]  # normal
    dup_profile += [random.randint(55, 70) for _ in range(80)]   # duplication (~2x)
    dup_profile += [random.randint(25, 35) for _ in range(150)]  # normal

    duplications = detect_duplications_by_depth(dup_profile, window_size=20, min_ratio=1.7, min_size=50)
    print(f"Duplications found: {len(duplications)}")
    for sv in duplications:
        print(f"  {classify_sv(sv)}")

    # --- Inversion detection ---
    print("\n--- Inversion Detection (Discordant Pairs) ---")
    read_pairs = []
    # Normal FR pairs
    for _ in range(100):
        pos = random.randint(0, 10000)
        read_pairs.append({"chrom1": "chr1", "pos1": pos, "chrom2": "chr1",
                           "pos2": pos + 300, "orientation": "FR"})
    # Inversion signal (FF pairs clustered)
    for _ in range(8):
        read_pairs.append({"chrom1": "chr1", "pos1": random.randint(5000, 5100),
                           "chrom2": "chr1", "pos2": random.randint(7000, 7100),
                           "orientation": "FF"})

    inversions = detect_inversions(read_pairs, min_support=3)
    print(f"Inversions found: {len(inversions)}")
    for sv in inversions:
        print(f"  {classify_sv(sv)}")

    # --- Translocation detection ---
    print("\n--- Translocation Detection (Inter-Chromosomal) ---")
    tra_pairs = []
    for _ in range(100):
        pos = random.randint(0, 10000)
        tra_pairs.append({"chrom1": "chr1", "pos1": pos, "chrom2": "chr1",
                          "pos2": pos + 300, "orientation": "FR"})
    # Translocation signal
    for _ in range(5):
        tra_pairs.append({"chrom1": "chr1", "pos1": random.randint(3000, 3100),
                          "chrom2": "chr5", "pos2": random.randint(8000, 8100),
                          "orientation": "FR"})

    translocations = detect_translocations(tra_pairs, min_support=3)
    print(f"Translocations found: {len(translocations)}")
    for sv in translocations:
        print(f"  {classify_sv(sv)}")

    # --- Summary ---
    all_svs = deletions + duplications + inversions + translocations
    print(f"\n--- Summary ---")
    print(f"Total structural variants detected: {len(all_svs)}")
    sv_types = defaultdict(int)
    for sv in all_svs:
        sv_types[sv["type"]] += 1
    for sv_type, count in sorted(sv_types.items()):
        print(f"  {sv_type}: {count}")
