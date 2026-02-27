"""
Problem 106: Find GC Skew Across a Genome

GC skew = (G - C) / (G + C) at each position.

In many bacterial genomes, GC skew switches sign at the origin
of replication (oriC) and the terminus. The minimum of the
cumulative GC skew often marks the oriC.
"""

from typing import Optional


def gc_skew_at_position(sequence: str, position: int, window: int = 1) -> float:
    """Calculate GC skew at a single position.

    Args:
        sequence: DNA string.
        position: Position in the sequence.
        window: Number of bases to consider.

    Returns:
        GC skew value (between -1.0 and 1.0).
    """
    seq = sequence.upper()
    region = seq[position:position + window]
    g = region.count("G")
    c = region.count("C")
    if g + c == 0:
        return 0.0
    return (g - c) / (g + c)


def gc_skew_profile(
    sequence: str, window_size: int = 1
) -> list[float]:
    """Calculate GC skew across the entire sequence.

    For each position, compute (G - C) / (G + C) in a window.

    Args:
        sequence: DNA string.
        window_size: Window size for smoothing.

    Returns:
        List of GC skew values, one per valid position.
    """
    seq = sequence.upper()
    skew = []
    for i in range(len(seq) - window_size + 1):
        window = seq[i:i + window_size]
        g = window.count("G")
        c = window.count("C")
        if g + c == 0:
            skew.append(0.0)
        else:
            skew.append((g - c) / (g + c))
    return skew


def cumulative_gc_skew(sequence: str) -> list[float]:
    """Calculate cumulative GC skew.

    Walk along the sequence. At each G, add +1. At each C, add -1.
    The cumulative sum reveals the replication origin (minimum point).

    Args:
        sequence: DNA string.

    Returns:
        List of cumulative skew values (length = len(sequence) + 1).
    """
    seq = sequence.upper()
    skew_values = [0.0]
    cumulative = 0.0

    for base in seq:
        if base == "G":
            cumulative += 1
        elif base == "C":
            cumulative -= 1
        skew_values.append(cumulative)

    return skew_values


def find_ori_candidate(sequence: str) -> int:
    """Find the candidate origin of replication.

    The minimum of the cumulative GC skew is the most likely position
    of the origin of replication in a bacterial genome.

    Args:
        sequence: DNA string.

    Returns:
        Position (0-based) of the minimum cumulative GC skew.
    """
    skew = cumulative_gc_skew(sequence)
    min_val = min(skew)
    return skew.index(min_val)


def gc_skew_windows(
    sequence: str, window_size: int = 1000, step: int = 500
) -> list[tuple[int, float]]:
    """Calculate windowed GC skew for large sequences.

    Args:
        sequence: DNA string.
        window_size: Size of each window.
        step: Step between windows.

    Returns:
        List of (window_center, gc_skew) tuples.
    """
    seq = sequence.upper()
    results = []
    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i:i + window_size]
        g = window.count("G")
        c = window.count("C")
        if g + c == 0:
            skew = 0.0
        else:
            skew = (g - c) / (g + c)
        center = i + window_size // 2
        results.append((center, skew))
    return results


def plot_gc_skew_text(
    skew_data: list[tuple[int, float]], width: int = 50
) -> str:
    """Create a text-based plot of GC skew.

    Args:
        skew_data: List of (position, skew) tuples.
        width: Width of the plot area.

    Returns:
        Multi-line string with a horizontal bar chart.
    """
    lines = []
    center = width // 2
    for pos, skew in skew_data:
        bar_offset = int(skew * center)
        if bar_offset >= 0:
            bar = " " * center + "#" * min(bar_offset, center)
            bar = bar[:width]
        else:
            start = max(center + bar_offset, 0)
            bar = " " * start + "#" * (center - start)

        lines.append(f"  pos {pos:>6}: {bar:>{width}} {skew:>+.3f}")
    return "\n".join(lines)


if __name__ == "__main__":
    # --- Simple example ---
    print("=== GC Skew: Simple Example ===")
    simple_seq = "GCGCGCATATATATGCGCGCATATAT"
    skew = gc_skew_profile(simple_seq, window_size=5)
    print(f"Sequence: {simple_seq}")
    print(f"GC skew (window=5):")
    for i, s in enumerate(skew):
        window = simple_seq[i:i + 5]
        print(f"  pos {i:>2}: {window} -> skew={s:+.3f}")

    # --- Cumulative GC skew ---
    print("\n=== Cumulative GC Skew ===")
    cum_skew = cumulative_gc_skew(simple_seq)
    print("Position  Cumulative_Skew")
    for i, val in enumerate(cum_skew):
        base = simple_seq[i] if i < len(simple_seq) else "-"
        marker = " <-- minimum (oriC candidate)" if val == min(cum_skew) else ""
        print(f"  {i:>3}  {base}    {val:>+6.1f}{marker}")

    ori = find_ori_candidate(simple_seq)
    print(f"\nOriC candidate position: {ori}")

    # --- Simulate a bacterial-like genome ---
    print("\n=== Simulated Bacterial Genome GC Skew ===")
    # Leading strand: more G than C (positive skew)
    # Lagging strand: more C than G (negative skew)
    leading = "GGGATGGGATGGGATGGGATGGGATGGG" * 10  # G-rich = positive skew
    lagging = "CCCATCCCATCCCATCCCATCCCATCCC" * 10  # C-rich = negative skew
    bacterial_genome = leading + lagging
    print(f"Genome length: {len(bacterial_genome)} bp")
    print(f"Leading strand (G-rich): first {len(leading)} bp")
    print(f"Lagging strand (C-rich): last {len(lagging)} bp")

    # Windowed skew
    windowed = gc_skew_windows(bacterial_genome, window_size=50, step=50)
    print("\nWindowed GC skew:")
    print(plot_gc_skew_text(windowed))

    # Find oriC
    ori_pos = find_ori_candidate(bacterial_genome)
    print(f"\nOriC candidate: position {ori_pos}")
    print(f"Expected transition zone: ~{len(leading)} (where G-rich switches to C-rich)")

    # Cumulative skew summary
    cum = cumulative_gc_skew(bacterial_genome)
    print(f"\nCumulative skew: min={min(cum):.1f} at pos {cum.index(min(cum))}, "
          f"max={max(cum):.1f} at pos {cum.index(max(cum))}")
