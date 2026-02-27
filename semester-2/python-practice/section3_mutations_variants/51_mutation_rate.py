"""
Problem 51: Calculate Mutation Rate (Mutations Per Base Pair)

Biological Context:
    The mutation rate is a fundamental measure in genetics, expressed as the
    number of mutations per base pair (bp) per unit (e.g., per generation,
    per year, or per cell division).

    Key reference values:
      - Human germline mutation rate: ~1.0-1.5 x 10^-8 per bp per generation
      - Human genome has ~3.2 billion bp, so ~50-100 new mutations per person
      - Somatic mutation rate varies by tissue/cancer type:
        * Melanoma: ~10-50 mutations per Mb (megabase)
        * Lung cancer: ~5-20 per Mb
        * Childhood cancers: ~0.5-1 per Mb

    Calculating mutation rates from sequencing data helps estimate mutational
    burden, compare between samples, and assess evolutionary divergence.

Task:
    Given the number of detected mutations and the size of the analyzed region,
    calculate the mutation rate in different units.
"""


def calculate_mutation_rate(
    n_mutations: int,
    region_size_bp: int,
    generations: int = 1,
) -> dict:
    """
    Calculate mutation rate in various units.

    Args:
        n_mutations: Total number of mutations observed.
        region_size_bp: Size of the analyzed genomic region in base pairs.
        generations: Number of generations (for per-generation rate).

    Returns:
        Dict with various rate metrics.
    """
    if region_size_bp <= 0:
        raise ValueError("Region size must be positive.")

    rate_per_bp = n_mutations / region_size_bp
    rate_per_kb = rate_per_bp * 1000
    rate_per_mb = rate_per_bp * 1_000_000

    rate_per_bp_per_gen = rate_per_bp / generations if generations > 0 else None

    return {
        "n_mutations": n_mutations,
        "region_size_bp": region_size_bp,
        "rate_per_bp": rate_per_bp,
        "rate_per_kb": rate_per_kb,
        "rate_per_mb": rate_per_mb,
        "rate_per_bp_per_generation": rate_per_bp_per_gen,
        "scientific_notation": f"{rate_per_bp:.2e}",
    }


def compare_mutation_rates(samples: list[dict]) -> list[dict]:
    """
    Calculate and compare mutation rates across multiple samples.

    Args:
        samples: List of dicts with 'name', 'n_mutations', and 'region_size_bp'.

    Returns:
        List of result dicts with rate calculations for each sample.
    """
    results = []
    for sample in samples:
        rate_info = calculate_mutation_rate(
            sample["n_mutations"],
            sample["region_size_bp"],
        )
        rate_info["name"] = sample["name"]
        results.append(rate_info)

    # Sort by rate (highest first)
    results.sort(key=lambda x: x["rate_per_mb"], reverse=True)
    return results


def estimate_divergence_time(
    n_differences: int,
    sequence_length: int,
    mutation_rate_per_bp_per_year: float,
) -> float:
    """
    Estimate divergence time between two sequences using molecular clock.

    Time = D / (2 * L * mu)
    where D = number of differences, L = sequence length, mu = mutation rate.
    Factor of 2 because both lineages accumulate mutations.

    Args:
        n_differences: Number of nucleotide differences.
        sequence_length: Length of the compared sequences.
        mutation_rate_per_bp_per_year: Mutation rate per base pair per year.

    Returns:
        Estimated divergence time in years.
    """
    if sequence_length <= 0 or mutation_rate_per_bp_per_year <= 0:
        raise ValueError("Sequence length and mutation rate must be positive.")

    return n_differences / (2 * sequence_length * mutation_rate_per_bp_per_year)


if __name__ == "__main__":
    # --- Example 1: Single sample mutation rate ---
    print("=== Example 1: Mutation Rate Calculation ===\n")

    n_mut = 85
    region = 3_200_000_000  # ~human genome size
    rate = calculate_mutation_rate(n_mut, region, generations=1)

    print(f"Mutations detected:   {rate['n_mutations']}")
    print(f"Region analyzed:      {rate['region_size_bp']:,} bp "
          f"({rate['region_size_bp']/1e9:.1f} Gb)")
    print(f"Rate per bp:          {rate['scientific_notation']}")
    print(f"Rate per kb:          {rate['rate_per_kb']:.6f}")
    print(f"Rate per Mb:          {rate['rate_per_mb']:.4f}")

    # --- Example 2: Compare tumor types ---
    print("\n=== Example 2: Comparing Mutation Burden Across Tumor Types ===\n")

    # Mutations per exome (~30 Mb target)
    exome_size = 30_000_000

    tumor_samples = [
        {"name": "Melanoma",           "n_mutations": 600,  "region_size_bp": exome_size},
        {"name": "Lung_Adenocarcinoma","n_mutations": 300,  "region_size_bp": exome_size},
        {"name": "Breast_Cancer",      "n_mutations": 90,   "region_size_bp": exome_size},
        {"name": "AML (Leukemia)",     "n_mutations": 15,   "region_size_bp": exome_size},
        {"name": "Pediatric_Brain",    "n_mutations": 10,   "region_size_bp": exome_size},
    ]

    results = compare_mutation_rates(tumor_samples)

    print(f"{'Tumor Type':<25s}  {'Mutations':>10s}  {'Rate/Mb':>10s}  "
          f"{'Bar'}")
    print("-" * 65)
    max_rate = max(r["rate_per_mb"] for r in results)
    for r in results:
        bar_len = int(r["rate_per_mb"] / max_rate * 30) if max_rate > 0 else 0
        bar = "#" * bar_len
        print(f"{r['name']:<25s}  {r['n_mutations']:>10d}  "
              f"{r['rate_per_mb']:>10.2f}  {bar}")

    # --- Example 3: Molecular clock divergence estimate ---
    print("\n=== Example 3: Molecular Clock (Human-Chimp Divergence) ===\n")

    # Simplified example
    n_diff = 40_000_000          # ~40 million differences
    seq_len = 3_000_000_000      # ~3 billion aligned bases
    mu = 1e-9                    # ~1 x 10^-9 per bp per year

    years = estimate_divergence_time(n_diff, seq_len, mu)
    print(f"Nucleotide differences:  {n_diff:,}")
    print(f"Aligned sequence length: {seq_len:,} bp")
    print(f"Mutation rate:           {mu:.1e} per bp per year")
    print(f"Estimated divergence:    {years:,.0f} years "
          f"(~{years/1e6:.1f} million years)")
