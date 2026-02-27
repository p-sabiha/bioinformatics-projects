"""
Problem 117: Detect Batch Effects in Expression Data

Batch effects are systematic technical differences between groups
of samples processed at different times/labs/platforms. They can
mask real biological signals and must be detected and corrected.

Detection approaches:
  - Compare mean/variance between batches
  - Check if samples cluster by batch rather than biology
  - Correlation analysis between batches
"""

import math
from collections import defaultdict
from typing import Optional


def compute_sample_stats(
    expression: dict[str, float],
) -> dict[str, float]:
    """Compute basic statistics for a single sample's expression values.

    Args:
        expression: Gene -> expression value.

    Returns:
        Dict with mean, median, std, min, max.
    """
    values = list(expression.values())
    n = len(values)
    if n == 0:
        return {"mean": 0, "median": 0, "std": 0, "min": 0, "max": 0}

    mean = sum(values) / n
    sorted_vals = sorted(values)
    median = sorted_vals[n // 2]
    variance = sum((v - mean) ** 2 for v in values) / n
    std = math.sqrt(variance)

    return {
        "mean": mean,
        "median": median,
        "std": std,
        "min": min(values),
        "max": max(values),
    }


def compute_batch_statistics(
    samples: dict[str, dict[str, float]],
    batch_labels: dict[str, str],
) -> dict[str, dict[str, float]]:
    """Compute aggregate statistics per batch.

    Args:
        samples: Sample -> {gene: expression}.
        batch_labels: Sample -> batch identifier.

    Returns:
        Batch -> aggregate statistics dict.
    """
    batches: dict[str, list[dict[str, float]]] = defaultdict(list)
    for sample, expr in samples.items():
        batch = batch_labels.get(sample, "unknown")
        batches[batch].append(expr)

    batch_stats = {}
    for batch, sample_list in batches.items():
        # Average expression per gene across samples in this batch
        gene_sums: dict[str, float] = defaultdict(float)
        gene_counts: dict[str, int] = defaultdict(int)
        for expr in sample_list:
            for gene, val in expr.items():
                gene_sums[gene] += val
                gene_counts[gene] += 1

        avg_expr = {g: gene_sums[g] / gene_counts[g] for g in gene_sums}
        stats = compute_sample_stats(avg_expr)
        stats["n_samples"] = len(sample_list)
        stats["n_genes"] = len(avg_expr)
        batch_stats[batch] = stats

    return batch_stats


def detect_mean_shift(
    samples: dict[str, dict[str, float]],
    batch_labels: dict[str, str],
    threshold: float = 0.2,
) -> dict[str, float]:
    """Detect batch effects by comparing mean expression across batches.

    A large difference in global mean between batches suggests a
    systematic technical bias.

    Args:
        samples: Sample -> {gene: expression}.
        batch_labels: Sample -> batch.
        threshold: Minimum relative difference to flag.

    Returns:
        Dict with batch means and flag.
    """
    batch_means: dict[str, list[float]] = defaultdict(list)
    for sample, expr in samples.items():
        batch = batch_labels.get(sample, "unknown")
        sample_mean = sum(expr.values()) / len(expr) if expr else 0
        batch_means[batch].append(sample_mean)

    batch_avg = {
        batch: sum(means) / len(means)
        for batch, means in batch_means.items()
    }

    # Compare all pairs
    batch_names = sorted(batch_avg.keys())
    comparisons = {}
    for i in range(len(batch_names)):
        for j in range(i + 1, len(batch_names)):
            b1, b2 = batch_names[i], batch_names[j]
            avg = (batch_avg[b1] + batch_avg[b2]) / 2
            if avg > 0:
                rel_diff = abs(batch_avg[b1] - batch_avg[b2]) / avg
            else:
                rel_diff = 0
            comparisons[f"{b1}_vs_{b2}"] = {
                "batch1_mean": batch_avg[b1],
                "batch2_mean": batch_avg[b2],
                "relative_difference": rel_diff,
                "batch_effect_detected": rel_diff > threshold,
            }

    return comparisons


def detect_variance_difference(
    samples: dict[str, dict[str, float]],
    batch_labels: dict[str, str],
) -> dict[str, dict[str, float]]:
    """Detect batch effects by comparing variance profiles.

    Args:
        samples: Sample -> {gene: expression}.
        batch_labels: Sample -> batch.

    Returns:
        Variance comparison between batches.
    """
    batch_variances: dict[str, list[float]] = defaultdict(list)
    for sample, expr in samples.items():
        batch = batch_labels.get(sample, "unknown")
        values = list(expr.values())
        if values:
            mean = sum(values) / len(values)
            var = sum((v - mean) ** 2 for v in values) / len(values)
            batch_variances[batch].append(var)

    result = {}
    for batch, variances in batch_variances.items():
        avg_var = sum(variances) / len(variances) if variances else 0
        result[batch] = {
            "mean_variance": avg_var,
            "mean_std": math.sqrt(avg_var),
            "n_samples": len(variances),
        }
    return result


def per_gene_batch_test(
    samples: dict[str, dict[str, float]],
    batch_labels: dict[str, str],
    fold_change_threshold: float = 1.5,
) -> list[dict]:
    """Find genes most affected by batch effects.

    For each gene, compare mean expression between batches.

    Args:
        samples: Sample -> {gene: expression}.
        batch_labels: Sample -> batch.
        fold_change_threshold: Minimum fold change to flag.

    Returns:
        List of genes with significant batch differences.
    """
    # Collect per-gene, per-batch values
    gene_batch_values: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    for sample, expr in samples.items():
        batch = batch_labels.get(sample, "unknown")
        for gene, val in expr.items():
            gene_batch_values[gene][batch].append(val)

    flagged_genes = []
    batch_names = sorted(set(batch_labels.values()))

    for gene, batch_vals in gene_batch_values.items():
        batch_means = {
            batch: sum(vals) / len(vals) if vals else 0
            for batch, vals in batch_vals.items()
        }

        if len(batch_means) < 2:
            continue

        means = list(batch_means.values())
        max_mean = max(means)
        min_mean = min(means)

        if min_mean > 0:
            fc = max_mean / min_mean
        else:
            fc = float('inf') if max_mean > 0 else 1.0

        if fc >= fold_change_threshold:
            flagged_genes.append({
                "gene": gene,
                "batch_means": batch_means,
                "fold_change": fc,
            })

    flagged_genes.sort(key=lambda x: x["fold_change"], reverse=True)
    return flagged_genes


if __name__ == "__main__":
    import random
    random.seed(42)

    # Simulate expression data with batch effect
    genes = ["TP53", "BRCA1", "EGFR", "MYC", "GAPDH", "ACTB", "KRAS", "PTEN",
             "RB1", "MLH1", "APC", "VHL"]

    # Batch A: processed on Monday (baseline)
    # Batch B: processed on Friday (systematically higher by ~30%)
    samples = {}
    batch_labels = {}

    for i in range(1, 4):
        sample = f"BatchA_S{i}"
        batch_labels[sample] = "BatchA"
        samples[sample] = {
            gene: random.gauss(100, 20) for gene in genes
        }

    for i in range(1, 4):
        sample = f"BatchB_S{i}"
        batch_labels[sample] = "BatchB"
        samples[sample] = {
            gene: random.gauss(130, 25) for gene in genes  # Shifted mean!
        }

    print("=== Batch Effect Detection ===\n")

    # --- Per-sample stats ---
    print("--- Per-Sample Statistics ---")
    for sample in sorted(samples.keys()):
        stats = compute_sample_stats(samples[sample])
        batch = batch_labels[sample]
        print(f"  {sample:>12} [{batch}]: mean={stats['mean']:.1f}, "
              f"std={stats['std']:.1f}, median={stats['median']:.1f}")

    # --- Batch-level stats ---
    print("\n--- Batch-Level Statistics ---")
    batch_stats = compute_batch_statistics(samples, batch_labels)
    for batch, stats in sorted(batch_stats.items()):
        print(f"  {batch}: n_samples={stats['n_samples']}, "
              f"mean={stats['mean']:.1f}, std={stats['std']:.1f}")

    # --- Mean shift detection ---
    print("\n--- Mean Shift Detection ---")
    comparisons = detect_mean_shift(samples, batch_labels, threshold=0.15)
    for comp_name, result in comparisons.items():
        status = "BATCH EFFECT" if result["batch_effect_detected"] else "OK"
        print(f"  {comp_name}: "
              f"means={result['batch1_mean']:.1f} vs {result['batch2_mean']:.1f}, "
              f"rel_diff={result['relative_difference']:.3f} [{status}]")

    # --- Variance comparison ---
    print("\n--- Variance Comparison ---")
    var_result = detect_variance_difference(samples, batch_labels)
    for batch, stats in sorted(var_result.items()):
        print(f"  {batch}: mean_std={stats['mean_std']:.1f}, "
              f"n_samples={stats['n_samples']}")

    # --- Per-gene batch effects ---
    print("\n--- Genes Most Affected by Batch ---")
    flagged = per_gene_batch_test(samples, batch_labels, fold_change_threshold=1.2)
    if flagged:
        for g in flagged[:5]:
            means_str = ", ".join(f"{b}={m:.1f}" for b, m in g["batch_means"].items())
            print(f"  {g['gene']:>8}: FC={g['fold_change']:.2f} ({means_str})")
    else:
        print("  No genes with FC >= 1.2 between batches")

    print("\n--- Recommendation ---")
    any_batch_effect = any(r["batch_effect_detected"] for r in comparisons.values())
    if any_batch_effect:
        print("  WARNING: Batch effects detected! Consider normalization")
        print("  (e.g., ComBat, quantile normalization) before analysis.")
    else:
        print("  No significant batch effects detected.")
