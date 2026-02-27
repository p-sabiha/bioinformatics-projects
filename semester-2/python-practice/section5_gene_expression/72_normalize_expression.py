"""
72. Normalize Gene Expression

Problem:
    Raw gene expression counts vary between samples due to differences in
    sequencing depth, library size, or technical variability. Normalization
    adjusts values so samples become comparable.

Biological Context:
    In RNA-seq, a sample sequenced more deeply will have higher raw counts
    for all genes, not because those genes are more active. CPM (Counts Per
    Million) normalization divides each gene's count by the total counts in
    that sample and multiplies by 1,000,000, making values comparable across
    samples. Simple scaling normalizes to a reference sample's total.
"""

from typing import Dict, List


def normalize_cpm(expression: Dict[str, Dict[str, float]],
                  samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Normalize expression values using Counts Per Million (CPM).

    CPM = (gene_count / total_counts_in_sample) * 1,000,000

    Args:
        expression: Dict mapping gene -> {sample: raw_count}.
        samples: List of sample names.

    Returns:
        New dict with CPM-normalized values.
    """
    # Calculate total counts per sample
    sample_totals: Dict[str, float] = {s: 0.0 for s in samples}
    for gene_vals in expression.values():
        for sample in samples:
            sample_totals[sample] += gene_vals.get(sample, 0.0)

    # Normalize
    normalized: Dict[str, Dict[str, float]] = {}
    for gene, gene_vals in expression.items():
        normalized[gene] = {}
        for sample in samples:
            total = sample_totals[sample]
            if total > 0:
                normalized[gene][sample] = (gene_vals[sample] / total) * 1_000_000
            else:
                normalized[gene][sample] = 0.0

    return normalized


def normalize_scaling(expression: Dict[str, Dict[str, float]],
                      samples: List[str],
                      target_total: float = 1_000_000) -> Dict[str, Dict[str, float]]:
    """
    Normalize by scaling each sample to a target total.

    Each sample's counts are multiplied by (target_total / sample_total).

    Args:
        expression: Dict mapping gene -> {sample: raw_count}.
        samples: List of sample names.
        target_total: The target sum for each sample after normalization.

    Returns:
        New dict with scaled values.
    """
    sample_totals: Dict[str, float] = {s: 0.0 for s in samples}
    for gene_vals in expression.values():
        for sample in samples:
            sample_totals[sample] += gene_vals.get(sample, 0.0)

    normalized: Dict[str, Dict[str, float]] = {}
    for gene, gene_vals in expression.items():
        normalized[gene] = {}
        for sample in samples:
            total = sample_totals[sample]
            if total > 0:
                scale_factor = target_total / total
                normalized[gene][sample] = gene_vals[sample] * scale_factor
            else:
                normalized[gene][sample] = 0.0

    return normalized


def print_comparison(expression: Dict[str, Dict[str, float]],
                     normalized: Dict[str, Dict[str, float]],
                     samples: List[str], label: str) -> None:
    """Print raw vs normalized values side by side."""
    print(f"\n{'Gene':<10}", end="")
    for s in samples:
        print(f"{'Raw_' + s:>14}{'Norm_' + s:>14}", end="")
    print()
    print("-" * (10 + 28 * len(samples)))

    for gene in expression:
        print(f"{gene:<10}", end="")
        for s in samples:
            raw = expression[gene][s]
            norm = normalized[gene][s]
            print(f"{raw:>14.1f}{norm:>14.1f}", end="")
        print()


if __name__ == "__main__":
    # Sample raw count data (simulating RNA-seq counts)
    # Note: Sample_B has higher total counts (deeper sequencing)
    samples = ["Sample_A", "Sample_B", "Sample_C"]
    expression = {
        "BRCA1": {"Sample_A": 150,  "Sample_B": 320,  "Sample_C": 180},
        "TP53":  {"Sample_A": 500,  "Sample_B": 1050, "Sample_C": 520},
        "EGFR":  {"Sample_A": 80,   "Sample_B": 170,  "Sample_C": 300},
        "MYC":   {"Sample_A": 350,  "Sample_B": 700,  "Sample_C": 370},
        "KRAS":  {"Sample_A": 60,   "Sample_B": 130,  "Sample_C": 250},
        "PTEN":  {"Sample_A": 200,  "Sample_B": 420,  "Sample_C": 190},
        "VEGFA": {"Sample_A": 40,   "Sample_B": 90,   "Sample_C": 400},
        "CDH1":  {"Sample_A": 180,  "Sample_B": 380,  "Sample_C": 160},
    }

    print("=== Gene Expression Normalization ===")

    # Show raw totals per sample
    print("\nRaw library sizes (total counts per sample):")
    for s in samples:
        total = sum(expression[g][s] for g in expression)
        print(f"  {s}: {total:,.0f}")

    # CPM normalization
    cpm_normalized = normalize_cpm(expression, samples)
    print("\n--- CPM Normalization ---")
    print_comparison(expression, cpm_normalized, samples, "CPM")

    # Verify CPM totals = 1,000,000 per sample
    print("\nVerification - CPM totals per sample:")
    for s in samples:
        total = sum(cpm_normalized[g][s] for g in cpm_normalized)
        print(f"  {s}: {total:,.0f}")

    # Scaling normalization
    scaled = normalize_scaling(expression, samples, target_total=10000)
    print("\n--- Scaling Normalization (target=10,000) ---")
    print_comparison(expression, scaled, samples, "Scaled")

    print("\nKey insight: After normalization, Sample_B's values are")
    print("comparable to Sample_A despite having ~2x the raw counts.")
