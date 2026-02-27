"""
73. Remove Low-Expressed Genes

Problem:
    Expression matrices often contain genes with very low or zero expression
    across most samples. These genes add noise and increase the burden of
    multiple testing correction. Filtering them out improves statistical
    power and reduces false discoveries.

Biological Context:
    Not all ~20,000 human genes are expressed in every tissue or condition.
    In a typical RNA-seq experiment, thousands of genes may have negligible
    counts. Common filtering strategies:
    - Remove genes with mean expression below a threshold
    - Remove genes expressed in fewer than N samples
    - Remove genes below a minimum count in all samples
"""

from typing import Dict, List, Tuple


def filter_by_mean(expression: Dict[str, Dict[str, float]],
                   samples: List[str],
                   min_mean: float = 5.0) -> Dict[str, Dict[str, float]]:
    """
    Remove genes whose mean expression across samples is below min_mean.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        min_mean: Minimum mean expression to keep a gene.

    Returns:
        Filtered expression dict.
    """
    filtered = {}
    for gene, values in expression.items():
        mean_val = sum(values[s] for s in samples) / len(samples)
        if mean_val >= min_mean:
            filtered[gene] = values
    return filtered


def filter_by_min_samples(expression: Dict[str, Dict[str, float]],
                          samples: List[str],
                          min_count: float = 1.0,
                          min_samples: int = 2) -> Dict[str, Dict[str, float]]:
    """
    Keep genes expressed above min_count in at least min_samples samples.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        min_count: Minimum expression value to consider a gene "expressed".
        min_samples: Minimum number of samples where gene must be expressed.

    Returns:
        Filtered expression dict.
    """
    filtered = {}
    for gene, values in expression.items():
        n_expressed = sum(1 for s in samples if values[s] >= min_count)
        if n_expressed >= min_samples:
            filtered[gene] = values
    return filtered


def filter_by_max_value(expression: Dict[str, Dict[str, float]],
                        samples: List[str],
                        min_max: float = 10.0) -> Dict[str, Dict[str, float]]:
    """
    Keep genes whose maximum expression in any sample is at least min_max.

    This removes genes that are consistently low across all conditions.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        min_max: Minimum of the maximum expression value.

    Returns:
        Filtered expression dict.
    """
    filtered = {}
    for gene, values in expression.items():
        max_val = max(values[s] for s in samples)
        if max_val >= min_max:
            filtered[gene] = values
    return filtered


def summarize_filtering(original: Dict, filtered: Dict, method: str) -> None:
    """Print a summary of how many genes were removed."""
    n_orig = len(original)
    n_kept = len(filtered)
    n_removed = n_orig - n_kept
    pct_removed = (n_removed / n_orig * 100) if n_orig > 0 else 0
    print(f"  {method}:")
    print(f"    Original: {n_orig} genes")
    print(f"    Kept:     {n_kept} genes")
    print(f"    Removed:  {n_removed} genes ({pct_removed:.1f}%)")

    removed_genes = [g for g in original if g not in filtered]
    if removed_genes:
        print(f"    Removed:  {', '.join(removed_genes)}")
    print()


if __name__ == "__main__":
    # Sample expression data with some low-expressed genes
    samples = ["Tumor_1", "Tumor_2", "Normal_1", "Normal_2"]
    expression = {
        "TP53":   {"Tumor_1": 45.2, "Tumor_2": 50.1, "Normal_1": 38.7, "Normal_2": 42.3},
        "BRCA1":  {"Tumor_1": 12.5, "Tumor_2": 9.8,  "Normal_1": 15.3, "Normal_2": 14.1},
        "MYC":    {"Tumor_1": 30.0, "Tumor_2": 35.2, "Normal_1": 28.5, "Normal_2": 31.8},
        "EGFR":   {"Tumor_1": 22.4, "Tumor_2": 18.9, "Normal_1": 7.9,  "Normal_2": 6.5},
        "OR7D4":  {"Tumor_1": 0.1,  "Tumor_2": 0.0,  "Normal_1": 0.2,  "Normal_2": 0.0},
        "TSPY1":  {"Tumor_1": 0.0,  "Tumor_2": 0.0,  "Normal_1": 0.0,  "Normal_2": 0.0},
        "KRTAP1": {"Tumor_1": 0.5,  "Tumor_2": 0.3,  "Normal_1": 0.8,  "Normal_2": 0.1},
        "PTEN":   {"Tumor_1": 10.5, "Tumor_2": 8.2,  "Normal_1": 22.1, "Normal_2": 19.8},
        "CASQ2":  {"Tumor_1": 2.1,  "Tumor_2": 1.8,  "Normal_1": 3.5,  "Normal_2": 2.9},
        "MUC7":   {"Tumor_1": 0.0,  "Tumor_2": 15.0, "Normal_1": 0.0,  "Normal_2": 0.0},
        "CDH1":   {"Tumor_1": 7.3,  "Tumor_2": 8.1,  "Normal_1": 20.2, "Normal_2": 19.5},
        "SPRR3":  {"Tumor_1": 1.0,  "Tumor_2": 0.5,  "Normal_1": 0.3,  "Normal_2": 0.2},
    }

    print("=== Remove Low-Expressed Genes ===\n")

    # Show all genes with their mean expression
    print("All genes and their mean expression:")
    print(f"  {'Gene':<10} {'Mean':>8}  {'Values':>40}")
    print("  " + "-" * 60)
    for gene in expression:
        vals = [expression[gene][s] for s in samples]
        mean_val = sum(vals) / len(vals)
        vals_str = ", ".join(f"{v:.1f}" for v in vals)
        print(f"  {gene:<10} {mean_val:>8.2f}  [{vals_str}]")

    # Method 1: Filter by mean expression
    print("\n--- Filtering Results ---\n")
    filtered_mean = filter_by_mean(expression, samples, min_mean=5.0)
    summarize_filtering(expression, filtered_mean, "Mean >= 5.0")

    # Method 2: Filter by minimum samples
    filtered_samples = filter_by_min_samples(expression, samples,
                                              min_count=1.0, min_samples=3)
    summarize_filtering(expression, filtered_samples,
                       "Count >= 1.0 in at least 3 samples")

    # Method 3: Filter by max value
    filtered_max = filter_by_max_value(expression, samples, min_max=10.0)
    summarize_filtering(expression, filtered_max, "Max value >= 10.0")

    # Combined strict filtering
    print("--- Combined Strict Filter ---")
    print("  (Mean >= 5.0 AND expressed in >= 3 samples)\n")
    combined = filter_by_mean(expression, samples, min_mean=5.0)
    combined = filter_by_min_samples(combined, samples,
                                      min_count=1.0, min_samples=3)
    summarize_filtering(expression, combined, "Combined filter")

    print("Genes passing combined filter:")
    for gene in combined:
        vals = [combined[gene][s] for s in samples]
        mean_val = sum(vals) / len(vals)
        print(f"  {gene:<10} mean={mean_val:.2f}")
