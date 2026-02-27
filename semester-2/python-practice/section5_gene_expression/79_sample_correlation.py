"""
79. Compute Pearson Correlation Between Samples

Problem:
    Calculate the Pearson correlation coefficient between pairs of samples
    based on their gene expression profiles. High correlation indicates
    similar expression patterns.

Biological Context:
    Sample correlation is a key quality control metric:
    - Biological replicates should have r > 0.95 (often > 0.99 for good data)
    - Samples from the same tissue/condition should correlate well
    - Low correlation between replicates suggests a problematic sample
    - A correlation heatmap can reveal batch effects or sample swaps
"""

import math
import statistics
from typing import Dict, List, Tuple


def pearson_correlation(x: List[float], y: List[float]) -> float:
    """
    Compute Pearson correlation coefficient between two vectors.

    r = sum((xi - mean_x)(yi - mean_y)) / sqrt(sum((xi-mean_x)^2) * sum((yi-mean_y)^2))

    Args:
        x: First vector of values.
        y: Second vector of values (same length as x).

    Returns:
        Pearson r value in range [-1, 1].
    """
    n = len(x)
    if n != len(y) or n < 2:
        raise ValueError("Vectors must have the same length and at least 2 elements")

    mean_x = statistics.mean(x)
    mean_y = statistics.mean(y)

    # Deviations from mean
    dx = [xi - mean_x for xi in x]
    dy = [yi - mean_y for yi in y]

    # Numerator: sum of products of deviations
    numerator = sum(dxi * dyi for dxi, dyi in zip(dx, dy))

    # Denominator: product of standard deviations (unnormalized)
    ss_x = sum(dxi ** 2 for dxi in dx)
    ss_y = sum(dyi ** 2 for dyi in dy)

    denominator = math.sqrt(ss_x * ss_y)

    if denominator == 0:
        return 0.0  # No variation in one or both vectors

    return numerator / denominator


def correlation_matrix(expression: Dict[str, Dict[str, float]],
                       samples: List[str]) -> List[List[float]]:
    """
    Compute pairwise Pearson correlation matrix between all samples.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.

    Returns:
        2D correlation matrix.
    """
    genes = list(expression.keys())
    n = len(samples)
    corr = [[0.0] * n for _ in range(n)]

    for i in range(n):
        corr[i][i] = 1.0  # Self-correlation is always 1
        for j in range(i + 1, n):
            vec_i = [expression[g][samples[i]] for g in genes]
            vec_j = [expression[g][samples[j]] for g in genes]
            r = pearson_correlation(vec_i, vec_j)
            corr[i][j] = r
            corr[j][i] = r

    return corr


def find_outlier_samples(corr: List[List[float]],
                         samples: List[str],
                         min_correlation: float = 0.9) -> List[Tuple[str, float]]:
    """
    Identify samples with low average correlation to others.

    Args:
        corr: Correlation matrix.
        samples: Sample names.
        min_correlation: Threshold below which a sample is flagged.

    Returns:
        List of (sample, avg_correlation) for flagged samples.
    """
    outliers = []
    n = len(samples)

    for i in range(n):
        # Average correlation with all other samples
        avg_r = sum(corr[i][j] for j in range(n) if j != i) / (n - 1)
        if avg_r < min_correlation:
            outliers.append((samples[i], avg_r))

    outliers.sort(key=lambda x: x[1])
    return outliers


if __name__ == "__main__":
    # Expression data with replicates and one outlier sample
    samples = [
        "Normal_1", "Normal_2", "Normal_3",
        "Tumor_1", "Tumor_2", "Tumor_3",
        "Outlier_X"  # A problematic sample (contaminated/swapped)
    ]

    expression = {
        "TP53":   {"Normal_1": 40,  "Normal_2": 42,  "Normal_3": 38,
                   "Tumor_1": 85,   "Tumor_2": 88,   "Tumor_3": 82,   "Outlier_X": 200},
        "EGFR":   {"Normal_1": 20,  "Normal_2": 22,  "Normal_3": 18,
                   "Tumor_1": 80,   "Tumor_2": 75,   "Tumor_3": 82,   "Outlier_X": 5},
        "MYC":    {"Normal_1": 25,  "Normal_2": 28,  "Normal_3": 24,
                   "Tumor_1": 60,   "Tumor_2": 62,   "Tumor_3": 58,   "Outlier_X": 150},
        "PTEN":   {"Normal_1": 35,  "Normal_2": 38,  "Normal_3": 32,
                   "Tumor_1": 10,   "Tumor_2": 12,   "Tumor_3": 8,    "Outlier_X": 90},
        "CDH1":   {"Normal_1": 30,  "Normal_2": 28,  "Normal_3": 32,
                   "Tumor_1": 8,    "Tumor_2": 10,   "Tumor_3": 7,    "Outlier_X": 60},
        "GAPDH":  {"Normal_1": 100, "Normal_2": 102, "Normal_3": 98,
                   "Tumor_1": 99,   "Tumor_2": 101,  "Tumor_3": 100,  "Outlier_X": 50},
        "ACTB":   {"Normal_1": 110, "Normal_2": 108, "Normal_3": 112,
                   "Tumor_1": 108,  "Tumor_2": 112,  "Tumor_3": 110,  "Outlier_X": 300},
        "VEGFA":  {"Normal_1": 15,  "Normal_2": 18,  "Normal_3": 14,
                   "Tumor_1": 70,   "Tumor_2": 68,   "Tumor_3": 72,   "Outlier_X": 10},
        "BCL2":   {"Normal_1": 45,  "Normal_2": 48,  "Normal_3": 42,
                   "Tumor_1": 50,   "Tumor_2": 52,   "Tumor_3": 48,   "Outlier_X": 180},
        "RB1":    {"Normal_1": 38,  "Normal_2": 40,  "Normal_3": 36,
                   "Tumor_1": 15,   "Tumor_2": 18,   "Tumor_3": 14,   "Outlier_X": 70},
    }

    print("=== Sample Correlation Analysis ===\n")

    # Compute correlation matrix
    corr = correlation_matrix(expression, samples)

    # Print correlation matrix
    print("Pearson Correlation Matrix:")
    print(f"{'':>12}", end="")
    for s in samples:
        print(f"{s:>12}", end="")
    print()

    for i, s in enumerate(samples):
        print(f"{s:>12}", end="")
        for j in range(len(samples)):
            r = corr[i][j]
            print(f"{r:>12.4f}", end="")
        print()

    # Average correlation per sample
    print("\n--- Average Correlation Per Sample ---")
    print(f"{'Sample':<14} {'Avg Corr':>10} {'Status':>12}")
    print("-" * 38)
    for i, s in enumerate(samples):
        avg_r = sum(corr[i][j] for j in range(len(samples)) if j != i) / (len(samples) - 1)
        status = "OK" if avg_r > 0.8 else "WARNING"
        print(f"{s:<14} {avg_r:>10.4f} {status:>12}")

    # Find outliers
    print("\n--- Outlier Detection (threshold: r < 0.8) ---")
    outliers = find_outlier_samples(corr, samples, min_correlation=0.8)
    if outliers:
        for sample, avg_r in outliers:
            print(f"  FLAGGED: {sample} (avg correlation = {avg_r:.4f})")
        print("\n  Recommendation: Investigate flagged samples for quality issues,")
        print("  contamination, or possible sample swaps.")
    else:
        print("  No outlier samples detected.")

    # Within-group correlations
    print("\n--- Within-Group Correlations ---")
    groups = {
        "Normal": ["Normal_1", "Normal_2", "Normal_3"],
        "Tumor":  ["Tumor_1", "Tumor_2", "Tumor_3"],
    }
    for group_name, group_samples in groups.items():
        indices = [samples.index(s) for s in group_samples]
        group_corrs = []
        for ii in range(len(indices)):
            for jj in range(ii + 1, len(indices)):
                group_corrs.append(corr[indices[ii]][indices[jj]])
        avg = statistics.mean(group_corrs)
        min_r = min(group_corrs)
        print(f"  {group_name}: avg r = {avg:.4f}, min r = {min_r:.4f}")

    print("\nHigh within-group correlations (>0.99) indicate good replicate quality.")
