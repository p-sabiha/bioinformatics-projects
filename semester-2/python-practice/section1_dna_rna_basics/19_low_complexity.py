"""
Problem 19: Detect Low-Complexity Regions in DNA
===================================================
Identify regions of a DNA sequence that have low complexity
(dominated by one or few bases, or simple repeats).

Concept:
    Low-complexity regions are stretches of DNA with biased base
    composition or simple repetitive patterns. Examples:
    - Poly-A tails: AAAAAAAAAA
    - Dinucleotide repeats: CACACACACACA
    - AT-rich regions: AATATAATAAT

    These regions are important because:
    - They can cause false positives in sequence searches (BLAST masks them)
    - They're often non-coding
    - Microsatellites (short tandem repeats) are used as genetic markers
    - Expansion of repeats causes diseases (e.g., Huntington's: CAG repeats)

    We measure complexity using Shannon entropy:
    - High entropy = high complexity (all bases roughly equal)
    - Low entropy = low complexity (dominated by few bases)
    - Max entropy for DNA = log2(4) = 2.0 bits
"""

import math


def shannon_entropy(sequence: str) -> float:
    """Calculate Shannon entropy of a sequence.

    Args:
        sequence: A DNA sequence string.

    Returns:
        Shannon entropy in bits (0.0 to 2.0 for DNA).
        0 = single character repeated, 2.0 = all 4 bases equally frequent.
    """
    sequence = sequence.upper()
    if len(sequence) == 0:
        return 0.0

    freq = {}
    for base in sequence:
        freq[base] = freq.get(base, 0) + 1

    entropy = 0.0
    length = len(sequence)
    for count in freq.values():
        if count > 0:
            p = count / length
            entropy -= p * math.log2(p)

    return entropy


def find_low_complexity_regions(
    dna: str,
    window_size: int = 20,
    entropy_threshold: float = 1.0,
    step: int = 1,
) -> list[dict]:
    """Scan a DNA sequence with a sliding window to find low-complexity regions.

    Args:
        dna: A DNA sequence string.
        window_size: Size of the sliding window.
        entropy_threshold: Regions with entropy below this are flagged.
        step: Step size for the sliding window.

    Returns:
        List of dicts with 'start', 'end', 'entropy', 'sequence'.
    """
    dna = dna.upper()
    low_complexity = []

    for i in range(0, len(dna) - window_size + 1, step):
        window = dna[i:i + window_size]
        entropy = shannon_entropy(window)
        if entropy < entropy_threshold:
            low_complexity.append({
                "start": i,
                "end": i + window_size,
                "entropy": entropy,
                "sequence": window,
            })

    # Merge overlapping regions
    if not low_complexity:
        return []

    merged = [low_complexity[0]]
    for region in low_complexity[1:]:
        if region["start"] <= merged[-1]["end"]:
            # Extend the previous region
            merged[-1]["end"] = max(merged[-1]["end"], region["end"])
            merged[-1]["entropy"] = min(merged[-1]["entropy"], region["entropy"])
            merged[-1]["sequence"] = dna[merged[-1]["start"]:merged[-1]["end"]]
        else:
            merged.append(region)

    return merged


if __name__ == "__main__":
    # Demonstrate entropy for different sequence types
    print("--- Shannon Entropy Examples ---")
    examples = [
        ("AAAAAAAAAA", "Poly-A"),
        ("ATATATATAT", "AT repeat"),
        ("ATCGATCGAT", "ATCG repeat"),
        ("ATGCAGTCAG", "Mixed (higher complexity)"),
        ("ACGTACGTAC", "Balanced"),
    ]
    for seq, label in examples:
        e = shannon_entropy(seq)
        print(f"  {label:.<30} {seq}  entropy = {e:.3f} bits")

    print(f"\n  Max possible entropy for DNA: {math.log2(4):.3f} bits")
    print()

    # Scan a sequence with embedded low-complexity regions
    dna = (
        "ATGCGATCGATCGATCG"        # Normal region
        "AAAAAAAAAAAAAAAAAAAAAA"    # Poly-A (low complexity)
        "GCTAGCTAGCTAGCTAG"         # Normal
        "CACACACACACACACACACACAC"    # CA repeat (low complexity)
        "ATGCGGCTAGCATGCA"          # Normal
    )

    print("--- Low-Complexity Region Detection ---")
    print(f"Sequence length: {len(dna)} bp")
    print(f"Sequence: {dna[:60]}...")
    print()

    regions = find_low_complexity_regions(dna, window_size=15, entropy_threshold=1.2)
    print(f"Found {len(regions)} low-complexity region(s) (window=15, threshold=1.2):")
    for r in regions:
        print(f"  Position {r['start']}-{r['end']}: entropy={r['entropy']:.3f}")
        print(f"    Sequence: {r['sequence']}")
    print()

    # Full entropy profile
    print("--- Entropy Profile (window=10) ---")
    window = 10
    for i in range(0, len(dna) - window + 1, window):
        w = dna[i:i + window]
        e = shannon_entropy(w)
        bar = "#" * int(e * 15)
        flag = " << LOW" if e < 1.0 else ""
        print(f"  {i:>3}-{i + window:<3}: {w}  H={e:.2f} {bar}{flag}")
