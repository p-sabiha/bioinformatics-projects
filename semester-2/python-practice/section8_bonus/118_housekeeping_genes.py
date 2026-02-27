"""
Problem 118: Identify Housekeeping Genes Across Samples

Housekeeping genes are expressed at relatively constant levels
across all tissues, conditions, and samples. They are used as:
  - Internal controls for qPCR normalization
  - Reference genes for RNA-seq quality control
  - Baseline comparisons in differential expression

Criteria for a housekeeping gene:
  1. Expressed in all samples (no zeros)
  2. Low coefficient of variation (CV) across samples
  3. Moderate-to-high expression level
"""

import math
from typing import Optional


def coefficient_of_variation(values: list[float]) -> float:
    """Calculate the coefficient of variation (CV = std / mean).

    Args:
        values: List of numeric values.

    Returns:
        CV as a fraction. Lower CV = more stable.
    """
    if not values:
        return float("inf")
    n = len(values)
    mean = sum(values) / n
    if mean == 0:
        return float("inf")
    variance = sum((v - mean) ** 2 for v in values) / n
    std = math.sqrt(variance)
    return std / mean


def find_housekeeping_genes(
    expression_matrix: dict[str, dict[str, float]],
    max_cv: float = 0.3,
    min_expression: float = 10.0,
    require_all_samples: bool = True,
) -> list[dict]:
    """Identify housekeeping genes from an expression matrix.

    Args:
        expression_matrix: Sample -> {gene: expression_value}.
        max_cv: Maximum allowed coefficient of variation.
        min_expression: Minimum mean expression level.
        require_all_samples: Require expression > 0 in all samples.

    Returns:
        List of housekeeping gene dicts, sorted by CV (most stable first).
    """
    # Get all genes and all samples
    all_samples = list(expression_matrix.keys())
    all_genes: set[str] = set()
    for expr in expression_matrix.values():
        all_genes.update(expr.keys())

    housekeeping = []
    for gene in sorted(all_genes):
        # Collect expression values across all samples
        values = []
        expressed_in_all = True
        for sample in all_samples:
            val = expression_matrix[sample].get(gene, 0)
            values.append(val)
            if val == 0:
                expressed_in_all = False

        # Check criteria
        if require_all_samples and not expressed_in_all:
            continue

        mean_expr = sum(values) / len(values) if values else 0
        if mean_expr < min_expression:
            continue

        cv = coefficient_of_variation(values)
        if cv > max_cv:
            continue

        housekeeping.append({
            "gene": gene,
            "mean_expression": mean_expr,
            "cv": cv,
            "min_value": min(values),
            "max_value": max(values),
            "n_samples_expressed": sum(1 for v in values if v > 0),
            "total_samples": len(values),
        })

    housekeeping.sort(key=lambda g: g["cv"])
    return housekeeping


def rank_reference_genes(
    expression_matrix: dict[str, dict[str, float]],
    candidate_genes: Optional[list[str]] = None,
) -> list[dict]:
    """Rank candidate reference genes by stability.

    Args:
        expression_matrix: Sample -> {gene: expression}.
        candidate_genes: Specific genes to evaluate (default: all genes).

    Returns:
        Ranked list of genes with stability metrics.
    """
    all_samples = list(expression_matrix.keys())

    if candidate_genes is None:
        candidate_genes_set: set[str] = set()
        for expr in expression_matrix.values():
            candidate_genes_set.update(expr.keys())
        candidate_genes = sorted(candidate_genes_set)

    ranked = []
    for gene in candidate_genes:
        values = [
            expression_matrix[s].get(gene, 0)
            for s in all_samples
        ]
        nonzero = [v for v in values if v > 0]
        if not nonzero:
            continue

        mean_expr = sum(values) / len(values)
        cv = coefficient_of_variation(values)
        fold_range = max(values) / min(nonzero) if min(nonzero) > 0 else float("inf")

        # Stability score: lower is better
        # Combines CV (weight 0.6) and fold range (weight 0.4)
        stability_score = cv * 0.6 + (fold_range - 1) / 10 * 0.4

        ranked.append({
            "gene": gene,
            "mean_expression": mean_expr,
            "cv": cv,
            "fold_range": fold_range,
            "stability_score": stability_score,
            "expressed_in": f"{sum(1 for v in values if v > 0)}/{len(values)}",
        })

    ranked.sort(key=lambda g: g["stability_score"])
    return ranked


def validate_housekeeping(
    expression_matrix: dict[str, dict[str, float]],
    gene: str,
) -> dict:
    """Validate a single gene as a potential housekeeping gene.

    Args:
        expression_matrix: Sample -> {gene: expression}.
        gene: Gene to validate.

    Returns:
        Validation report dict.
    """
    values = [
        expression_matrix[s].get(gene, 0)
        for s in expression_matrix
    ]
    nonzero = [v for v in values if v > 0]

    if not nonzero:
        return {"gene": gene, "verdict": "FAIL", "reason": "Not expressed in any sample"}

    mean = sum(values) / len(values)
    cv = coefficient_of_variation(values)
    pct_expressed = sum(1 for v in values if v > 0) / len(values) * 100

    # Criteria
    passes_expression = mean >= 10
    passes_cv = cv <= 0.3
    passes_ubiquity = pct_expressed == 100

    is_housekeeping = passes_expression and passes_cv and passes_ubiquity

    return {
        "gene": gene,
        "mean_expression": mean,
        "cv": cv,
        "pct_expressed": pct_expressed,
        "passes_expression": passes_expression,
        "passes_cv": passes_cv,
        "passes_ubiquity": passes_ubiquity,
        "verdict": "PASS (housekeeping)" if is_housekeeping else "FAIL",
    }


if __name__ == "__main__":
    import random
    random.seed(42)

    # Simulated expression data across 8 samples
    # Some genes are stable (housekeeping), others are variable
    samples = [f"Sample_{i}" for i in range(1, 9)]

    # Known housekeeping genes: stable across samples
    # Known variable genes: change between conditions
    expression_matrix = {}
    for sample in samples:
        expression_matrix[sample] = {
            # Stable housekeeping genes (low CV)
            "GAPDH":  random.gauss(500, 25),   # CV ~0.05
            "ACTB":   random.gauss(450, 30),   # CV ~0.07
            "18S":    random.gauss(1000, 40),  # CV ~0.04
            "B2M":    random.gauss(300, 20),   # CV ~0.07
            "HPRT1":  random.gauss(80, 6),     # CV ~0.08
            # Variable genes (high CV)
            "MYC":    random.gauss(200, 150),  # CV ~0.75
            "EGFR":   random.gauss(100, 80),   # CV ~0.80
            "TP53":   random.gauss(150, 100),  # CV ~0.67
            # Tissue-specific (absent in some)
            "INS":    random.choice([0, 0, 0, 0, 0, 500, 600, 550]),
            "HBB":    random.choice([0, 0, 0, 0, 0, 0, 1000, 1200]),
            # Low expression
            "RARE1":  random.gauss(2, 1),
        }

    print("=== Housekeeping Gene Identification ===\n")

    # --- Find housekeeping genes ---
    print("--- Housekeeping Genes (CV < 0.3, mean > 10) ---")
    hk_genes = find_housekeeping_genes(expression_matrix, max_cv=0.3, min_expression=10)
    for g in hk_genes:
        print(f"  {g['gene']:>8}: mean={g['mean_expression']:>7.1f}, CV={g['cv']:.3f}, "
              f"range={g['min_value']:.1f}-{g['max_value']:.1f}")

    # --- Rank reference genes ---
    print("\n--- Reference Gene Ranking (all genes) ---")
    ranked = rank_reference_genes(expression_matrix)
    for i, g in enumerate(ranked, 1):
        print(f"  {i:>2}. {g['gene']:>8}: CV={g['cv']:.3f}, fold_range={g['fold_range']:.2f}, "
              f"stability={g['stability_score']:.3f}, expressed={g['expressed_in']}")

    # --- Validate specific genes ---
    print("\n--- Gene Validation ---")
    test_genes = ["GAPDH", "ACTB", "MYC", "INS", "RARE1"]
    for gene in test_genes:
        result = validate_housekeeping(expression_matrix, gene)
        checks = []
        if "passes_expression" in result:
            checks.append(f"expr={'OK' if result['passes_expression'] else 'FAIL'}")
            checks.append(f"cv={'OK' if result['passes_cv'] else 'FAIL'}")
            checks.append(f"ubiquity={'OK' if result['passes_ubiquity'] else 'FAIL'}")
        print(f"  {gene:>8}: {result['verdict']}  ({', '.join(checks)})")
