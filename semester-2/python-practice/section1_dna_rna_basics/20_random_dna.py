"""
Problem 20: Randomly Generate DNA Sequences
==============================================
Generate random DNA sequences with various properties.

Concept:
    Random DNA sequences are useful for:
    - Testing bioinformatics tools and pipelines
    - Creating negative controls for motif searches
    - Simulating mutations and evolution
    - Statistical analysis (comparing real vs random sequences)

    You can generate sequences with:
    - Uniform base distribution (25% each)
    - Custom base probabilities (e.g., GC-rich or AT-rich)
    - Specific GC content

    Uses only the standard library `random` module.
"""

import random


def random_dna(length: int, seed: int | None = None) -> str:
    """Generate a random DNA sequence with uniform base distribution.

    Args:
        length: Number of bases to generate.
        seed: Optional random seed for reproducibility.

    Returns:
        A random DNA sequence string.
    """
    if seed is not None:
        random.seed(seed)
    return "".join(random.choice("ATGC") for _ in range(length))


def random_dna_weighted(
    length: int,
    weights: dict[str, float] | None = None,
    seed: int | None = None,
) -> str:
    """Generate a random DNA sequence with custom base probabilities.

    Args:
        length: Number of bases to generate.
        weights: Dict mapping each base to its probability weight.
                 Weights are normalized automatically.
                 Default: uniform (0.25 each).
        seed: Optional random seed for reproducibility.

    Returns:
        A random DNA sequence string.
    """
    if seed is not None:
        random.seed(seed)

    if weights is None:
        weights = {"A": 0.25, "T": 0.25, "G": 0.25, "C": 0.25}

    bases = list(weights.keys())
    probs = list(weights.values())

    # random.choices uses weights (doesn't need to sum to 1)
    return "".join(random.choices(bases, weights=probs, k=length))


def random_dna_gc_content(
    length: int,
    gc_fraction: float = 0.5,
    seed: int | None = None,
) -> str:
    """Generate a random DNA sequence with a target GC content.

    Args:
        length: Number of bases to generate.
        gc_fraction: Desired fraction of G+C bases (0.0 to 1.0).
        seed: Optional random seed for reproducibility.

    Returns:
        A random DNA sequence string with approximately the given GC content.
    """
    gc_weight = gc_fraction / 2    # Split equally between G and C
    at_weight = (1 - gc_fraction) / 2  # Split equally between A and T

    weights = {"A": at_weight, "T": at_weight, "G": gc_weight, "C": gc_weight}
    return random_dna_weighted(length, weights, seed)


def random_dna_with_motif(
    length: int,
    motif: str,
    num_insertions: int = 1,
    seed: int | None = None,
) -> str:
    """Generate a random DNA sequence with a specific motif inserted.

    Useful for creating test sequences where you know the answer.

    Args:
        length: Total length of the final sequence.
        motif: The motif to insert.
        num_insertions: How many times to insert the motif.
        seed: Optional random seed for reproducibility.

    Returns:
        A random DNA sequence with the motif embedded.
    """
    if seed is not None:
        random.seed(seed)

    # Generate background sequence (longer than needed)
    bg_length = length - (len(motif) * num_insertions)
    if bg_length < 0:
        raise ValueError("Sequence too short to fit all motif insertions")

    bg = list(random_dna(bg_length))

    # Insert motifs at random positions
    result = bg[:]
    for _ in range(num_insertions):
        pos = random.randint(0, len(result))
        for j, base in enumerate(motif):
            result.insert(pos + j, base)

    return "".join(result[:length])


if __name__ == "__main__":
    # 1. Basic random DNA
    print("--- Uniform Random DNA ---")
    seq = random_dna(50, seed=42)
    print(f"  Sequence: {seq}")
    gc = (seq.count("G") + seq.count("C")) / len(seq) * 100
    print(f"  GC content: {gc:.1f}%")
    print()

    # 2. GC-rich and AT-rich sequences
    print("--- Custom GC Content ---")
    for target_gc in [0.2, 0.5, 0.8]:
        seq = random_dna_gc_content(100, gc_fraction=target_gc, seed=42)
        actual_gc = (seq.count("G") + seq.count("C")) / len(seq) * 100
        print(f"  Target GC={target_gc*100:.0f}%  Actual={actual_gc:.1f}%  {seq[:40]}...")
    print()

    # 3. Weighted bases
    print("--- Weighted Bases ---")
    weights = {"A": 0.1, "T": 0.1, "G": 0.4, "C": 0.4}
    seq = random_dna_weighted(80, weights, seed=42)
    counts = {b: seq.count(b) for b in "ATGC"}
    print(f"  Weights: {weights}")
    print(f"  Sequence: {seq}")
    print(f"  Actual counts: {counts}")
    print()

    # 4. Sequence with embedded motif
    print("--- Random DNA with Embedded Motif ---")
    motif = "GAATTC"  # EcoRI site
    seq = random_dna_with_motif(60, motif, num_insertions=2, seed=42)
    print(f"  Motif: {motif}")
    print(f"  Sequence: {seq}")
    # Find where the motif ended up
    positions = []
    start = 0
    while True:
        pos = seq.find(motif, start)
        if pos == -1:
            break
        positions.append(pos)
        start = pos + 1
    print(f"  Motif found at positions: {positions}")
    print()

    # 5. Reproducibility demo
    print("--- Reproducibility (same seed = same sequence) ---")
    seq_a = random_dna(30, seed=123)
    seq_b = random_dna(30, seed=123)
    seq_c = random_dna(30, seed=456)
    print(f"  Seed 123: {seq_a}")
    print(f"  Seed 123: {seq_b}  {'(identical)' if seq_a == seq_b else '(different!)'}")
    print(f"  Seed 456: {seq_c}  {'(identical)' if seq_a == seq_c else '(different)'}")
