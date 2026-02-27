"""
Problem 88: Sliding Window on DNA Sequences

Apply the sliding window technique to compute GC content across a DNA
sequence. Sliding windows are fundamental in bioinformatics for smoothing
noisy signals and detecting regional patterns (GC-rich regions, CpG islands,
repeat density, etc.).
"""


def gc_content(seq: str) -> float:
    """Calculate GC content of a DNA string.

    Args:
        seq: DNA string.

    Returns:
        Fraction of G+C bases (0.0 to 1.0).
    """
    if not seq:
        return 0.0
    seq = seq.upper()
    gc = sum(1 for base in seq if base in "GC")
    return gc / len(seq)


def sliding_window_gc(
    sequence: str, window_size: int, step: int = 1
) -> list[tuple[int, float]]:
    """Compute GC content in a sliding window across a sequence.

    Args:
        sequence: DNA string.
        window_size: Number of bases per window.
        step: Number of bases to advance between windows.

    Returns:
        List of (start_position, gc_fraction) tuples.
    """
    results: list[tuple[int, float]] = []
    seq = sequence.upper()

    if len(seq) < window_size:
        return [(0, gc_content(seq))]

    # Initialize the first window
    gc_count = sum(1 for b in seq[:window_size] if b in "GC")
    results.append((0, gc_count / window_size))

    # Slide the window efficiently (add new base, remove old base)
    if step == 1:
        for i in range(1, len(seq) - window_size + 1):
            # Remove the base leaving the window
            if seq[i - 1] in "GC":
                gc_count -= 1
            # Add the base entering the window
            if seq[i + window_size - 1] in "GC":
                gc_count += 1
            results.append((i, gc_count / window_size))
    else:
        # For step > 1, recalculate each window
        for i in range(step, len(seq) - window_size + 1, step):
            window = seq[i:i + window_size]
            gc_frac = sum(1 for b in window if b in "GC") / window_size
            results.append((i, gc_frac))

    return results


def find_gc_rich_regions(
    sequence: str,
    window_size: int = 100,
    step: int = 50,
    threshold: float = 0.6,
) -> list[tuple[int, int, float]]:
    """Identify GC-rich regions above a threshold.

    Args:
        sequence: DNA string.
        window_size: Window size in bases.
        step: Step size between windows.
        threshold: Minimum GC fraction to report.

    Returns:
        List of (start, end, gc_fraction) for regions above threshold.
    """
    gc_windows = sliding_window_gc(sequence, window_size, step)
    regions = []
    for start, gc_frac in gc_windows:
        if gc_frac >= threshold:
            regions.append((start, start + window_size, gc_frac))
    return regions


def sliding_window_base_freq(
    sequence: str, window_size: int, step: int = 1
) -> list[tuple[int, dict[str, float]]]:
    """Compute per-base frequency in sliding windows.

    Args:
        sequence: DNA string.
        window_size: Window size.
        step: Step size.

    Returns:
        List of (start_position, {base: frequency}) tuples.
    """
    results = []
    seq = sequence.upper()
    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i:i + window_size]
        freq = {}
        for base in "ACGT":
            freq[base] = window.count(base) / window_size
        results.append((i, freq))
    return results


def detect_at_rich_stretches(
    sequence: str,
    window_size: int = 20,
    threshold: float = 0.7,
) -> list[tuple[int, int, float]]:
    """Find AT-rich stretches (potential TATA boxes or AT-rich regulatory regions).

    Args:
        sequence: DNA string.
        window_size: Window size.
        threshold: Minimum AT fraction.

    Returns:
        List of (start, end, at_fraction) tuples.
    """
    results = []
    seq = sequence.upper()
    for i in range(len(seq) - window_size + 1):
        window = seq[i:i + window_size]
        at_frac = sum(1 for b in window if b in "AT") / window_size
        if at_frac >= threshold:
            results.append((i, i + window_size, at_frac))
    return results


def format_gc_plot(
    gc_data: list[tuple[int, float]], width: int = 50
) -> str:
    """Create a simple text-based GC content plot.

    Args:
        gc_data: List of (position, gc_fraction) tuples.
        width: Width of the bar chart.

    Returns:
        Multi-line string representing a horizontal bar chart.
    """
    lines = []
    for pos, gc_frac in gc_data:
        bar_len = int(gc_frac * width)
        bar = "#" * bar_len + "." * (width - bar_len)
        lines.append(f"  pos {pos:>5}: [{bar}] {gc_frac:.2f}")
    return "\n".join(lines)


if __name__ == "__main__":
    # --- GC content of a short sequence ---
    seq = "ATGCGCGCATATATATGCGCGCGCATATAT"
    print("=== GC Content ===")
    print(f"Sequence: {seq}")
    print(f"Overall GC: {gc_content(seq):.3f}")

    # --- Sliding window GC ---
    print("\n=== Sliding Window GC (window=10, step=5) ===")
    gc_windows = sliding_window_gc(seq, window_size=10, step=5)
    print(format_gc_plot(gc_windows))

    # --- Longer sequence with distinct regions ---
    print("\n=== GC-Rich Region Detection ===")
    # Construct a sequence with clear GC-rich and AT-rich zones
    mixed_seq = (
        "ATATATATATATATATAT"    # AT-rich
        "GCGCGCGCGCGCGCGCGC"   # GC-rich
        "AATTAATTAATTAATTAA"    # AT-rich
        "CCGGCCGGCCGGCCGGCC"    # GC-rich
        "ATATATAATTAATTAATT"    # AT-rich
    )
    print(f"Sequence length: {len(mixed_seq)} bp")

    gc_all = sliding_window_gc(mixed_seq, window_size=10, step=5)
    print("\nGC profile (window=10, step=5):")
    print(format_gc_plot(gc_all))

    rich = find_gc_rich_regions(mixed_seq, window_size=10, step=5, threshold=0.6)
    print(f"\nGC-rich regions (>=60%): {len(rich)} found")
    for start, end, gc_frac in rich:
        print(f"  {start}-{end}: GC={gc_frac:.2f}  {mixed_seq[start:end]}")

    # --- AT-rich stretch detection ---
    print("\n=== AT-Rich Stretches (>=70% AT, window=10) ===")
    at_regions = detect_at_rich_stretches(mixed_seq, window_size=10, threshold=0.7)
    print(f"Found {len(at_regions)} AT-rich windows")
    for start, end, at_frac in at_regions[:5]:
        print(f"  {start}-{end}: AT={at_frac:.2f}  {mixed_seq[start:end]}")

    # --- Per-base frequency ---
    print("\n=== Per-Base Frequency (window=18, step=18) ===")
    base_freq = sliding_window_base_freq(mixed_seq, window_size=18, step=18)
    for pos, freq in base_freq:
        freq_str = " ".join(f"{b}={f:.2f}" for b, f in freq.items())
        print(f"  pos {pos:>3}: {freq_str}")
