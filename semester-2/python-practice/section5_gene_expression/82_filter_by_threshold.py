"""
82. Filter Genes by Expression Threshold

Problem:
    Apply various threshold-based filters to select genes of interest
    from an expression matrix. This is a more comprehensive filtering
    script that combines multiple criteria.

Biological Context:
    Filtering is essential before differential expression analysis to:
    - Reduce the multiple testing burden (fewer genes = more power)
    - Remove unreliable low-count measurements
    - Focus on genes with biological relevance
    Common filters: minimum expression, variance filter, percentile-based
    cutoffs, and expression range filters.
"""

import math
import statistics
from typing import Dict, List, Callable, Tuple


def filter_by_min_expression(expression: Dict[str, Dict[str, float]],
                             samples: List[str],
                             min_value: float) -> Dict[str, Dict[str, float]]:
    """Keep genes where ALL samples have expression >= min_value."""
    return {
        gene: vals for gene, vals in expression.items()
        if all(vals[s] >= min_value for s in samples)
    }


def filter_by_mean_expression(expression: Dict[str, Dict[str, float]],
                              samples: List[str],
                              min_mean: float) -> Dict[str, Dict[str, float]]:
    """Keep genes where mean expression across samples >= min_mean."""
    return {
        gene: vals for gene, vals in expression.items()
        if statistics.mean(vals[s] for s in samples) >= min_mean
    }


def filter_by_variance(expression: Dict[str, Dict[str, float]],
                       samples: List[str],
                       min_variance: float) -> Dict[str, Dict[str, float]]:
    """Keep genes with variance across samples >= min_variance."""
    filtered = {}
    for gene, vals in expression.items():
        values = [vals[s] for s in samples]
        if len(values) > 1 and statistics.variance(values) >= min_variance:
            filtered[gene] = vals
    return filtered


def filter_by_percentile(expression: Dict[str, Dict[str, float]],
                         samples: List[str],
                         percentile: float = 25.0) -> Dict[str, Dict[str, float]]:
    """
    Remove the bottom X percentile of genes by mean expression.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        percentile: Bottom percentile to remove (e.g., 25 = remove bottom 25%).

    Returns:
        Filtered expression dict.
    """
    gene_means = []
    for gene, vals in expression.items():
        mean_val = statistics.mean(vals[s] for s in samples)
        gene_means.append((gene, mean_val))

    gene_means.sort(key=lambda x: x[1])
    cutoff_index = int(len(gene_means) * percentile / 100)
    genes_to_keep = {gm[0] for gm in gene_means[cutoff_index:]}

    return {gene: vals for gene, vals in expression.items() if gene in genes_to_keep}


def filter_by_range(expression: Dict[str, Dict[str, float]],
                    samples: List[str],
                    min_range: float) -> Dict[str, Dict[str, float]]:
    """Keep genes where (max - min) across samples >= min_range."""
    filtered = {}
    for gene, vals in expression.items():
        values = [vals[s] for s in samples]
        expr_range = max(values) - min(values)
        if expr_range >= min_range:
            filtered[gene] = vals
    return filtered


def filter_chain(expression: Dict[str, Dict[str, float]],
                 samples: List[str],
                 filters: List[Tuple[str, Callable]]) -> Dict[str, Dict[str, float]]:
    """
    Apply multiple filters sequentially, reporting results at each step.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        filters: List of (name, filter_function) tuples.

    Returns:
        Final filtered expression dict.
    """
    current = expression
    print(f"  Starting genes: {len(current)}")

    for name, filter_fn in filters:
        current = filter_fn(current)
        print(f"  After {name}: {len(current)} genes")

    return current


if __name__ == "__main__":
    samples = ["S1", "S2", "S3", "S4", "S5", "S6"]

    # Diverse expression data
    expression = {
        "TP53":    {"S1": 45, "S2": 50, "S3": 42, "S4": 48, "S5": 46, "S6": 44},
        "EGFR":    {"S1": 80, "S2": 85, "S3": 10, "S4": 78, "S5": 82, "S6": 12},
        "MYC":     {"S1": 30, "S2": 32, "S3": 28, "S4": 35, "S5": 31, "S6": 33},
        "PTEN":    {"S1": 22, "S2": 20, "S3": 25, "S4": 18, "S5": 24, "S6": 21},
        "OR7D4":   {"S1": 0.1,"S2": 0.0,"S3": 0.2,"S4": 0.0,"S5": 0.1,"S6": 0.0},
        "TSPY1":   {"S1": 0.0,"S2": 0.0,"S3": 0.0,"S4": 0.0,"S5": 0.0,"S6": 0.0},
        "KRTAP1":  {"S1": 0.5,"S2": 0.3,"S3": 0.8,"S4": 0.1,"S5": 0.4,"S6": 0.2},
        "GAPDH":   {"S1": 100,"S2": 102,"S3": 98, "S4": 101,"S5": 99, "S6": 100},
        "ACTB":    {"S1": 95, "S2": 96, "S3": 94, "S4": 97, "S5": 95, "S6": 96},
        "CDH1":    {"S1": 5,  "S2": 6,  "S3": 4,  "S4": 55, "S5": 58, "S6": 52},
        "VEGFA":   {"S1": 3,  "S2": 2,  "S3": 4,  "S4": 60, "S5": 65, "S6": 58},
        "RB1":     {"S1": 15, "S2": 14, "S3": 16, "S4": 13, "S5": 15, "S6": 14},
        "BRCA1":   {"S1": 12, "S2": 11, "S3": 13, "S4": 10, "S5": 12, "S6": 11},
        "MKI67":   {"S1": 2,  "S2": 3,  "S3": 1,  "S4": 40, "S5": 42, "S6": 38},
        "SPRR3":   {"S1": 1.0,"S2": 0.8,"S3": 1.2,"S4": 0.9,"S5": 1.1,"S6": 0.7},
    }

    print("=== Filter Genes by Expression Threshold ===\n")

    # Show all genes with stats
    print(f"{'Gene':<10} {'Mean':>8} {'Var':>10} {'Min':>8} {'Max':>8} {'Range':>8}")
    print("-" * 54)
    for gene in sorted(expression.keys()):
        vals = [expression[gene][s] for s in samples]
        mean_v = statistics.mean(vals)
        var_v = statistics.variance(vals) if len(vals) > 1 else 0.0
        print(f"{gene:<10} {mean_v:>8.1f} {var_v:>10.1f} {min(vals):>8.1f} "
              f"{max(vals):>8.1f} {max(vals)-min(vals):>8.1f}")

    # Apply individual filters
    print(f"\n--- Individual Filters ---")
    print(f"Total genes: {len(expression)}\n")

    f1 = filter_by_min_expression(expression, samples, min_value=1.0)
    print(f"Min expression >= 1.0 in ALL samples: {len(f1)} genes")
    print(f"  Kept: {', '.join(sorted(f1.keys()))}\n")

    f2 = filter_by_mean_expression(expression, samples, min_mean=10.0)
    print(f"Mean expression >= 10.0: {len(f2)} genes")
    print(f"  Kept: {', '.join(sorted(f2.keys()))}\n")

    f3 = filter_by_variance(expression, samples, min_variance=100.0)
    print(f"Variance >= 100.0: {len(f3)} genes")
    print(f"  Kept: {', '.join(sorted(f3.keys()))}")
    print(f"  (These are the most variable genes - likely differentially expressed)\n")

    f4 = filter_by_percentile(expression, samples, percentile=25)
    print(f"Remove bottom 25th percentile by mean: {len(f4)} genes kept")
    removed = [g for g in expression if g not in f4]
    print(f"  Removed: {', '.join(sorted(removed))}\n")

    f5 = filter_by_range(expression, samples, min_range=20.0)
    print(f"Range (max-min) >= 20.0: {len(f5)} genes")
    print(f"  Kept: {', '.join(sorted(f5.keys()))}\n")

    # Chained filtering (typical pipeline)
    print("--- Chained Filter Pipeline ---")
    final = filter_chain(expression, samples, [
        ("mean >= 5.0", lambda e: filter_by_mean_expression(e, samples, 5.0)),
        ("variance >= 10.0", lambda e: filter_by_variance(e, samples, 10.0)),
        ("range >= 5.0", lambda e: filter_by_range(e, samples, 5.0)),
    ])

    print(f"\nFinal gene set ({len(final)} genes):")
    for gene in sorted(final.keys()):
        vals = [final[gene][s] for s in samples]
        print(f"  {gene:<10} mean={statistics.mean(vals):.1f}, "
              f"var={statistics.variance(vals):.1f}")
