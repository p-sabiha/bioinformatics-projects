"""
Problem 119: Compare Expression Across Multiple Conditions/Time Points

Analyze gene expression changes across experimental conditions
or time series data. Common in:
  - Drug treatment time courses
  - Developmental biology
  - Disease progression studies

Tasks:
  - Identify genes that change significantly between conditions
  - Find temporal expression patterns
  - Cluster genes with similar profiles
"""

import math
from collections import defaultdict
from typing import Optional


def calculate_fold_changes(
    baseline: dict[str, float],
    conditions: dict[str, dict[str, float]],
    pseudocount: float = 1.0,
) -> dict[str, dict[str, float]]:
    """Calculate log2 fold change for each gene across conditions vs baseline.

    Args:
        baseline: Gene -> expression in baseline/control.
        conditions: Condition_name -> {gene: expression}.
        pseudocount: Added to avoid log(0).

    Returns:
        Condition -> {gene: log2_fold_change}.
    """
    result = {}
    for condition, expr in conditions.items():
        fc = {}
        all_genes = set(baseline.keys()) | set(expr.keys())
        for gene in all_genes:
            base_val = baseline.get(gene, 0) + pseudocount
            cond_val = expr.get(gene, 0) + pseudocount
            fc[gene] = math.log2(cond_val / base_val)
        result[condition] = fc
    return result


def find_differentially_expressed(
    fold_changes: dict[str, dict[str, float]],
    min_abs_log2fc: float = 1.0,
) -> dict[str, list[str]]:
    """Find genes differentially expressed in each condition.

    Args:
        fold_changes: Condition -> {gene: log2_fc}.
        min_abs_log2fc: Minimum absolute log2 fold change.

    Returns:
        Condition -> list of differentially expressed genes.
    """
    result = {}
    for condition, fc in fold_changes.items():
        de_genes = [
            gene for gene, lfc in fc.items()
            if abs(lfc) >= min_abs_log2fc
        ]
        de_genes.sort(key=lambda g: abs(fc[g]), reverse=True)
        result[condition] = de_genes
    return result


def classify_expression_pattern(
    gene_fc_across_conditions: list[float],
    threshold: float = 0.5,
) -> str:
    """Classify a gene's expression pattern across ordered conditions.

    Args:
        gene_fc_across_conditions: Log2 FC values in order.
        threshold: Minimum change to consider significant.

    Returns:
        Pattern description.
    """
    if not gene_fc_across_conditions:
        return "no data"

    all_up = all(fc > threshold for fc in gene_fc_across_conditions)
    all_down = all(fc < -threshold for fc in gene_fc_across_conditions)
    increasing = all(
        gene_fc_across_conditions[i] <= gene_fc_across_conditions[i + 1]
        for i in range(len(gene_fc_across_conditions) - 1)
    )
    decreasing = all(
        gene_fc_across_conditions[i] >= gene_fc_across_conditions[i + 1]
        for i in range(len(gene_fc_across_conditions) - 1)
    )
    constant = all(abs(fc) < threshold for fc in gene_fc_across_conditions)

    if constant:
        return "constant"
    elif all_up and increasing:
        return "monotonic_up"
    elif all_down and decreasing:
        return "monotonic_down"
    elif increasing:
        return "increasing"
    elif decreasing:
        return "decreasing"

    # Check for transient patterns
    peak_idx = gene_fc_across_conditions.index(max(gene_fc_across_conditions))
    trough_idx = gene_fc_across_conditions.index(min(gene_fc_across_conditions))

    if 0 < peak_idx < len(gene_fc_across_conditions) - 1:
        return "transient_up (peaks then returns)"
    elif 0 < trough_idx < len(gene_fc_across_conditions) - 1:
        return "transient_down (dips then returns)"

    return "complex"


def euclidean_distance(v1: list[float], v2: list[float]) -> float:
    """Calculate Euclidean distance between two vectors."""
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(v1, v2)))


def cluster_genes_by_profile(
    gene_profiles: dict[str, list[float]],
    n_clusters: int = 3,
    max_iterations: int = 20,
) -> dict[int, list[str]]:
    """Simple k-means-like clustering of gene expression profiles.

    Args:
        gene_profiles: Gene -> [fc_condition1, fc_condition2, ...].
        n_clusters: Number of clusters.
        max_iterations: Maximum iterations.

    Returns:
        Cluster_id -> list of gene names.
    """
    genes = list(gene_profiles.keys())
    profiles = [gene_profiles[g] for g in genes]
    n = len(genes)
    dims = len(profiles[0]) if profiles else 0

    if n <= n_clusters:
        return {i: [genes[i]] for i in range(n)}

    # Initialize centroids using first n_clusters genes
    centroids = [list(profiles[i]) for i in range(n_clusters)]

    assignments = [0] * n
    for iteration in range(max_iterations):
        # Assign each gene to nearest centroid
        new_assignments = []
        for profile in profiles:
            distances = [euclidean_distance(profile, c) for c in centroids]
            new_assignments.append(distances.index(min(distances)))

        if new_assignments == assignments:
            break
        assignments = new_assignments

        # Update centroids
        for k in range(n_clusters):
            cluster_profiles = [profiles[i] for i in range(n) if assignments[i] == k]
            if cluster_profiles:
                centroids[k] = [
                    sum(p[d] for p in cluster_profiles) / len(cluster_profiles)
                    for d in range(dims)
                ]

    # Build result
    clusters: dict[int, list[str]] = defaultdict(list)
    for i, gene in enumerate(genes):
        clusters[assignments[i]].append(gene)
    return dict(clusters)


def time_series_summary(
    time_points: list[str],
    expression_data: dict[str, dict[str, float]],
    genes_of_interest: list[str],
) -> str:
    """Generate a summary table of expression across time points.

    Args:
        time_points: Ordered list of condition/time labels.
        expression_data: Condition -> {gene: expression}.
        genes_of_interest: Genes to include.

    Returns:
        Formatted table string.
    """
    lines = []
    header = f"{'Gene':>10}"
    for tp in time_points:
        header += f"  {tp:>10}"
    header += "  Pattern"
    lines.append(header)
    lines.append("-" * len(header))

    baseline = expression_data[time_points[0]]
    for gene in genes_of_interest:
        row = f"{gene:>10}"
        fc_values = []
        for tp in time_points:
            val = expression_data[tp].get(gene, 0)
            row += f"  {val:>10.1f}"
            if tp != time_points[0]:
                base = baseline.get(gene, 0) + 1
                fc = math.log2((val + 1) / base)
                fc_values.append(fc)

        pattern = classify_expression_pattern(fc_values) if fc_values else "N/A"
        row += f"  {pattern}"
        lines.append(row)

    return "\n".join(lines)


if __name__ == "__main__":
    import random
    random.seed(42)

    # Simulate a drug treatment time course
    time_points = ["0h", "2h", "6h", "12h", "24h"]

    # Define expression patterns for different genes
    expression_data = {}
    expression_data["0h"] = {
        "EGFR": 100, "MYC": 200, "TP53": 150, "GAPDH": 500,
        "BRCA1": 80, "BCL2": 120, "FOS": 50, "JUN": 60,
        "CASP3": 90, "VEGF": 110,
    }

    # 2h: early response genes activate
    expression_data["2h"] = {
        "EGFR": 95, "MYC": 180, "TP53": 160, "GAPDH": 510,
        "BRCA1": 85, "BCL2": 100, "FOS": 300, "JUN": 250,
        "CASP3": 95, "VEGF": 100,
    }

    # 6h: sustained response
    expression_data["6h"] = {
        "EGFR": 50, "MYC": 100, "TP53": 300, "GAPDH": 490,
        "BRCA1": 150, "BCL2": 60, "FOS": 150, "JUN": 120,
        "CASP3": 200, "VEGF": 70,
    }

    # 12h: late response
    expression_data["12h"] = {
        "EGFR": 30, "MYC": 50, "TP53": 400, "GAPDH": 505,
        "BRCA1": 200, "BCL2": 40, "FOS": 70, "JUN": 65,
        "CASP3": 350, "VEGF": 50,
    }

    # 24h: resolution
    expression_data["24h"] = {
        "EGFR": 25, "MYC": 40, "TP53": 350, "GAPDH": 495,
        "BRCA1": 180, "BCL2": 35, "FOS": 55, "JUN": 58,
        "CASP3": 400, "VEGF": 45,
    }

    genes = list(expression_data["0h"].keys())

    print("=== Multi-Condition Expression Analysis ===")
    print(f"Time points: {time_points}")
    print(f"Genes: {len(genes)}\n")

    # --- Expression table ---
    print("--- Expression Table ---")
    summary = time_series_summary(time_points, expression_data, genes)
    print(summary)

    # --- Fold changes ---
    print("\n--- Log2 Fold Changes (vs 0h) ---")
    conditions_vs_baseline = {tp: expression_data[tp] for tp in time_points[1:]}
    fold_changes = calculate_fold_changes(expression_data["0h"], conditions_vs_baseline)

    header = f"{'Gene':>10}"
    for tp in time_points[1:]:
        header += f"  {tp:>8}"
    print(header)

    for gene in genes:
        row = f"{gene:>10}"
        for tp in time_points[1:]:
            lfc = fold_changes[tp].get(gene, 0)
            row += f"  {lfc:>+8.2f}"
        print(row)

    # --- Differentially expressed ---
    print("\n--- Differentially Expressed Genes (|log2FC| >= 1) ---")
    de_genes = find_differentially_expressed(fold_changes, min_abs_log2fc=1.0)
    for condition, genes_list in de_genes.items():
        print(f"  {condition}: {len(genes_list)} DE genes")
        for g in genes_list[:3]:
            lfc = fold_changes[condition][g]
            direction = "UP" if lfc > 0 else "DOWN"
            print(f"    {g}: log2FC={lfc:+.2f} ({direction})")

    # --- Gene clustering ---
    print("\n--- Gene Expression Clusters ---")
    gene_profiles = {}
    for gene in genes:
        profile = [fold_changes[tp].get(gene, 0) for tp in time_points[1:]]
        gene_profiles[gene] = profile

    clusters = cluster_genes_by_profile(gene_profiles, n_clusters=3)
    for cluster_id, cluster_genes in sorted(clusters.items()):
        print(f"\n  Cluster {cluster_id + 1}: {cluster_genes}")
        for g in cluster_genes:
            profile = gene_profiles[g]
            profile_str = " -> ".join(f"{v:+.2f}" for v in profile)
            print(f"    {g:>8}: {profile_str}")
