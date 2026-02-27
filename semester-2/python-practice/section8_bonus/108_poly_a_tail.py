"""
Problem 108: Detect Poly-A Tail in RNA Sequences

Most eukaryotic mRNAs have a poly-A (polyadenylation) tail at their
3' end, typically 100-250 adenines. The polyadenylation signal
(AAUAAA or variants) is located ~10-30 nt upstream of the cleavage site.

This program:
1. Detects poly-A tails at the 3' end of RNA/cDNA sequences
2. Finds polyadenylation signals (PAS)
3. Estimates tail length and quality
"""

from typing import Optional


# Known polyadenylation signal variants
# AATAAA is the canonical signal; others are less common
POLYADENYLATION_SIGNALS = {
    "AATAAA": {"frequency": "canonical (~60%)", "strength": "strong"},
    "ATTAAA": {"frequency": "~15%", "strength": "strong"},
    "AGTAAA": {"frequency": "~4%", "strength": "moderate"},
    "TATAAA": {"frequency": "~3%", "strength": "moderate"},
    "CATAAA": {"frequency": "~2%", "strength": "weak"},
    "GATAAA": {"frequency": "~2%", "strength": "weak"},
    "AATATA": {"frequency": "~2%", "strength": "weak"},
    "AATACA": {"frequency": "~1%", "strength": "weak"},
    "AATAGA": {"frequency": "~1%", "strength": "weak"},
    "ACTAAA": {"frequency": "~1%", "strength": "weak"},
}


def detect_poly_a_tail(
    sequence: str,
    min_tail_length: int = 10,
    max_non_a_fraction: float = 0.1,
) -> Optional[dict]:
    """Detect poly-A tail at the 3' end of a sequence.

    Scans from the 3' end backward, allowing a small fraction of non-A
    bases (sequencing errors are common in poly-A tails).

    Args:
        sequence: RNA or cDNA string (T or U accepted).
        min_tail_length: Minimum length to call as poly-A tail.
        max_non_a_fraction: Maximum fraction of non-A bases allowed.

    Returns:
        Dict with tail info, or None if no tail found.
    """
    # Normalize: convert U to T for DNA/RNA compatibility
    seq = sequence.upper().replace("U", "T")

    # Scan from the 3' end
    tail_start = len(seq)
    a_count = 0
    total = 0

    for i in range(len(seq) - 1, -1, -1):
        base = seq[i]
        total += 1
        if base == "A":
            a_count += 1
        non_a_frac = (total - a_count) / total
        if non_a_frac > max_non_a_fraction:
            break
        tail_start = i

    tail_length = len(seq) - tail_start
    if tail_length < min_tail_length:
        return None

    tail_seq = seq[tail_start:]
    a_in_tail = tail_seq.count("A")
    purity = a_in_tail / tail_length if tail_length > 0 else 0

    return {
        "tail_start": tail_start,
        "tail_end": len(seq),
        "tail_length": tail_length,
        "tail_sequence": tail_seq if tail_length <= 50 else tail_seq[:25] + "..." + tail_seq[-25:],
        "a_count": a_in_tail,
        "purity": purity,
        "quality": "high" if purity >= 0.95 else ("medium" if purity >= 0.9 else "low"),
    }


def find_polyadenylation_signal(
    sequence: str,
    search_region: int = 50,
) -> list[dict]:
    """Find polyadenylation signals upstream of the 3' end.

    The canonical PAS (AATAAA) is typically 10-30 nt upstream of the
    poly-A tail start.

    Args:
        sequence: DNA/RNA string.
        search_region: How many bases upstream to search.

    Returns:
        List of found signal dicts.
    """
    seq = sequence.upper().replace("U", "T")

    # First find the poly-A tail to know where to search
    tail_info = detect_poly_a_tail(seq, min_tail_length=5)
    if tail_info:
        search_end = tail_info["tail_start"]
    else:
        search_end = len(seq)

    search_start = max(0, search_end - search_region)
    search_seq = seq[search_start:search_end]

    signals = []
    for signal, info in POLYADENYLATION_SIGNALS.items():
        pos = 0
        while True:
            pos = search_seq.find(signal, pos)
            if pos == -1:
                break
            abs_pos = search_start + pos
            distance_to_tail = search_end - abs_pos - len(signal)
            signals.append({
                "signal": signal,
                "position": abs_pos,
                "distance_to_cleavage": distance_to_tail,
                "frequency": info["frequency"],
                "strength": info["strength"],
                "in_expected_range": 10 <= distance_to_tail <= 30,
            })
            pos += 1

    signals.sort(key=lambda s: s["position"])
    return signals


def trim_poly_a(
    sequence: str,
    min_tail_length: int = 10,
) -> tuple[str, int]:
    """Remove poly-A tail from a sequence.

    Common preprocessing step for RNA-seq analysis.

    Args:
        sequence: RNA/cDNA string.
        min_tail_length: Minimum tail length to trim.

    Returns:
        Tuple of (trimmed_sequence, bases_removed).
    """
    tail_info = detect_poly_a_tail(sequence, min_tail_length=min_tail_length)
    if tail_info is None:
        return (sequence, 0)

    trimmed = sequence[:tail_info["tail_start"]]
    removed = tail_info["tail_length"]
    return (trimmed, removed)


def estimate_tail_length_distribution(
    sequences: list[str],
    min_tail: int = 10,
) -> dict[str, float]:
    """Estimate poly-A tail length distribution across multiple sequences.

    Args:
        sequences: List of RNA/cDNA strings.
        min_tail: Minimum tail length to consider.

    Returns:
        Summary statistics of tail lengths.
    """
    tail_lengths = []
    no_tail_count = 0

    for seq in sequences:
        tail_info = detect_poly_a_tail(seq, min_tail_length=min_tail)
        if tail_info:
            tail_lengths.append(tail_info["tail_length"])
        else:
            no_tail_count += 1

    if not tail_lengths:
        return {
            "sequences_with_tail": 0,
            "sequences_without_tail": no_tail_count,
        }

    return {
        "sequences_with_tail": len(tail_lengths),
        "sequences_without_tail": no_tail_count,
        "mean_tail_length": sum(tail_lengths) / len(tail_lengths),
        "min_tail_length": min(tail_lengths),
        "max_tail_length": max(tail_lengths),
        "median_tail_length": sorted(tail_lengths)[len(tail_lengths) // 2],
    }


if __name__ == "__main__":
    # --- Detect poly-A tail ---
    print("=== Poly-A Tail Detection ===")
    test_sequences = [
        ("mRNA_with_tail", "ATGCGATCGATCGAATTCCGGAATAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
        ("mRNA_short_tail", "ATGCGATCGATCGAATTCCGGAATAAAAAAA"),
        ("mRNA_no_tail", "ATGCGATCGATCGAATTCCGGAATGCGCGC"),
        ("mRNA_noisy_tail", "ATGCGATCGAATTCCGGAATAAAAGAAAAAAAAAAAAAAAAA"),
    ]

    for name, seq in test_sequences:
        tail = detect_poly_a_tail(seq, min_tail_length=8)
        print(f"\n  {name}:")
        print(f"    Sequence: ...{seq[-40:]}")
        if tail:
            print(f"    Tail found: length={tail['tail_length']}, "
                  f"purity={tail['purity']:.2f}, quality={tail['quality']}")
            print(f"    Tail starts at: position {tail['tail_start']}")
        else:
            print(f"    No poly-A tail detected")

    # --- Polyadenylation signal detection ---
    print("\n=== Polyadenylation Signal Detection ===")
    # Construct a realistic mRNA 3' end
    mrna_3prime = (
        "GCGATCGATCGATCG"
        "AATAAA"           # Canonical PAS
        "GCGCGCGCGCGCGCGCGC"  # ~18 bp spacer
        "AAAAAAAAAAAAAAAAAAAAAAAAAA"  # Poly-A tail
    )
    print(f"3' sequence: {mrna_3prime}")

    signals = find_polyadenylation_signal(mrna_3prime)
    print(f"\nPolyadenylation signals found: {len(signals)}")
    for s in signals:
        status = "OK" if s["in_expected_range"] else "unusual distance"
        print(f"  {s['signal']} at pos {s['position']} "
              f"({s['strength']}, {s['frequency']})")
        print(f"    Distance to cleavage site: {s['distance_to_cleavage']} nt [{status}]")

    # --- Poly-A trimming ---
    print("\n=== Poly-A Tail Trimming ===")
    for name, seq in test_sequences:
        trimmed, removed = trim_poly_a(seq, min_tail_length=8)
        if removed > 0:
            print(f"  {name}: removed {removed} bases")
            print(f"    Before: ...{seq[-30:]}")
            print(f"    After:  ...{trimmed[-30:]}")
        else:
            print(f"  {name}: no trimming needed")

    # --- Tail length distribution ---
    print("\n=== Tail Length Distribution ===")
    import random
    random.seed(42)
    # Simulate mRNA sequences with varying poly-A tail lengths
    sim_seqs = []
    for _ in range(100):
        body = "".join(random.choice("ACGT") for _ in range(100))
        tail_len = random.choice([0, 0, 15, 20, 30, 50, 80, 100, 150])
        tail = "A" * tail_len
        sim_seqs.append(body + tail)

    dist = estimate_tail_length_distribution(sim_seqs, min_tail=10)
    for key, val in dist.items():
        if isinstance(val, float):
            print(f"  {key}: {val:.1f}")
        else:
            print(f"  {key}: {val}")
