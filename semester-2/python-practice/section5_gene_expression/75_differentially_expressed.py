"""
75. Identify Differentially Expressed Genes

Problem:
    Differential expression analysis identifies genes whose expression levels
    differ significantly between two conditions. This requires both a
    magnitude filter (fold change) and a statistical test (to ensure the
    difference is not due to random variation).

Biological Context:
    In a typical DE analysis, researchers compare conditions (e.g., disease
    vs healthy) and look for genes that are both:
    1. Substantially changed (|log2FC| > threshold)
    2. Statistically significant (p-value < alpha)

    This script implements a simple t-test approach. In real pipelines,
    tools like DESeq2 or edgeR use more sophisticated models, but the
    core logic is the same: fold change + statistical significance.
"""

import math
import statistics
from typing import Dict, List, Tuple, Optional


def welch_t_test(group1: List[float], group2: List[float]) -> Tuple[float, float]:
    """
    Perform Welch's t-test (unequal variance t-test) for two groups.

    Returns the t-statistic and an approximate two-tailed p-value.
    Uses the t-distribution approximation for small samples.

    Args:
        group1: Expression values for condition 1.
        group2: Expression values for condition 2.

    Returns:
        (t_statistic, p_value) tuple.
    """
    n1, n2 = len(group1), len(group2)
    mean1, mean2 = statistics.mean(group1), statistics.mean(group2)
    var1 = statistics.variance(group1) if n1 > 1 else 0.0
    var2 = statistics.variance(group2) if n2 > 1 else 0.0

    # Welch's t-statistic
    se = math.sqrt(var1 / n1 + var2 / n2) if (var1 / n1 + var2 / n2) > 0 else 1e-10
    t_stat = (mean1 - mean2) / se

    # Welch-Satterthwaite degrees of freedom
    num = (var1 / n1 + var2 / n2) ** 2
    denom_part1 = (var1 / n1) ** 2 / (n1 - 1) if n1 > 1 else 0
    denom_part2 = (var2 / n2) ** 2 / (n2 - 1) if n2 > 1 else 0
    denom = denom_part1 + denom_part2
    df = num / denom if denom > 0 else 1.0

    # Approximate p-value using the normal distribution for simplicity
    # (accurate for df > 30; rough approximation for smaller df)
    p_value = _approx_two_tailed_p(t_stat, df)

    return t_stat, p_value


def _approx_two_tailed_p(t: float, df: float) -> float:
    """
    Approximate two-tailed p-value from t-statistic.
    Uses a simple approximation based on the standard normal for large df,
    and a rougher approximation for small df.
    """
    # For a rough approximation, use: p ~ 2 * (1 - Phi(|t| * sqrt(df/(df+t^2))))
    # This is a crude but serviceable approximation without scipy
    x = abs(t)
    # Adjusted for df using the approximation t ~ N(0,1) for large df
    if df > 2:
        adjusted_t = x * math.sqrt((df - 2) / df)  # rough correction
    else:
        adjusted_t = x

    # Standard normal CDF approximation (Abramowitz and Stegun)
    p_one_tail = _normal_cdf(-adjusted_t)
    return 2.0 * p_one_tail


def _normal_cdf(x: float) -> float:
    """Approximate standard normal CDF using the error function."""
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def find_de_genes(expression: Dict[str, Dict[str, float]],
                  condition1_samples: List[str],
                  condition2_samples: List[str],
                  fc_threshold: float = 1.0,
                  p_threshold: float = 0.05,
                  pseudocount: float = 0.01) -> List[Dict]:
    """
    Identify differentially expressed genes between two conditions.

    Args:
        expression: Gene -> {sample: value} dict.
        condition1_samples: Sample names for condition 1 (e.g., treatment).
        condition2_samples: Sample names for condition 2 (e.g., control).
        fc_threshold: Minimum |log2FC| to consider biologically significant.
        p_threshold: Maximum p-value for statistical significance.
        pseudocount: Added to means to avoid log(0).

    Returns:
        List of dicts with gene info, sorted by |log2FC| descending.
    """
    results = []

    for gene, values in expression.items():
        vals1 = [values[s] for s in condition1_samples]
        vals2 = [values[s] for s in condition2_samples]

        mean1 = statistics.mean(vals1)
        mean2 = statistics.mean(vals2)

        # Fold change
        fc = (mean1 + pseudocount) / (mean2 + pseudocount)
        log2fc = math.log2(fc)

        # Statistical test
        t_stat, p_value = welch_t_test(vals1, vals2)

        # Classification
        is_significant = abs(log2fc) >= fc_threshold and p_value < p_threshold
        if log2fc >= fc_threshold and p_value < p_threshold:
            regulation = "UP"
        elif log2fc <= -fc_threshold and p_value < p_threshold:
            regulation = "DOWN"
        else:
            regulation = "NS"  # not significant

        results.append({
            "gene": gene,
            "mean_cond1": mean1,
            "mean_cond2": mean2,
            "fold_change": fc,
            "log2fc": log2fc,
            "t_statistic": t_stat,
            "p_value": p_value,
            "significant": is_significant,
            "regulation": regulation,
        })

    # Sort by |log2FC| descending
    results.sort(key=lambda r: abs(r["log2fc"]), reverse=True)
    return results


if __name__ == "__main__":
    # Simulated RNA-seq expression (3 replicates per condition)
    tumor = ["Tumor_1", "Tumor_2", "Tumor_3"]
    normal = ["Normal_1", "Normal_2", "Normal_3"]

    expression = {
        "TP53":   {"Tumor_1": 48, "Tumor_2": 52, "Tumor_3": 45,
                   "Normal_1": 40, "Normal_2": 42, "Normal_3": 38},
        "EGFR":   {"Tumor_1": 85, "Tumor_2": 90, "Tumor_3": 82,
                   "Normal_1": 20, "Normal_2": 22, "Normal_3": 18},
        "MYC":    {"Tumor_1": 60, "Tumor_2": 65, "Tumor_3": 58,
                   "Normal_1": 25, "Normal_2": 28, "Normal_3": 24},
        "PTEN":   {"Tumor_1": 8,  "Tumor_2": 10, "Tumor_3": 7,
                   "Normal_1": 35, "Normal_2": 38, "Normal_3": 32},
        "CDH1":   {"Tumor_1": 5,  "Tumor_2": 6,  "Tumor_3": 4,
                   "Normal_1": 30, "Normal_2": 28, "Normal_3": 32},
        "GAPDH":  {"Tumor_1": 100,"Tumor_2": 102,"Tumor_3": 98,
                   "Normal_1": 99, "Normal_2": 101,"Normal_3": 100},
        "ACTB":   {"Tumor_1": 110,"Tumor_2": 108,"Tumor_3": 112,
                   "Normal_1": 108,"Normal_2": 112,"Normal_3": 110},
        "VEGFA":  {"Tumor_1": 70, "Tumor_2": 75, "Tumor_3": 68,
                   "Normal_1": 15, "Normal_2": 18, "Normal_3": 14},
        "BCL2":   {"Tumor_1": 55, "Tumor_2": 50, "Tumor_3": 52,
                   "Normal_1": 48, "Normal_2": 50, "Normal_3": 46},
        "BRCA1":  {"Tumor_1": 12, "Tumor_2": 14, "Tumor_3": 11,
                   "Normal_1": 20, "Normal_2": 22, "Normal_3": 19},
    }

    print("=== Differential Expression Analysis: Tumor vs Normal ===\n")
    print(f"Conditions: Tumor ({len(tumor)} samples) vs Normal ({len(normal)} samples)")
    print(f"Criteria: |log2FC| >= 1.0 and p-value < 0.05\n")

    results = find_de_genes(expression, tumor, normal,
                            fc_threshold=1.0, p_threshold=0.05)

    # Print full table
    header = f"{'Gene':<10} {'TumorMean':>10} {'NormMean':>10} {'log2FC':>8} {'p-value':>10} {'Status':>8}"
    print(header)
    print("-" * len(header))

    for r in results:
        p_str = f"{r['p_value']:.4f}" if r['p_value'] >= 0.0001 else f"{r['p_value']:.2e}"
        marker = " ***" if r['significant'] else ""
        print(f"{r['gene']:<10} {r['mean_cond1']:>10.1f} {r['mean_cond2']:>10.1f} "
              f"{r['log2fc']:>+8.2f} {p_str:>10} {r['regulation']:>8}{marker}")

    # Summary
    de_genes = [r for r in results if r['significant']]
    up_genes = [r for r in de_genes if r['regulation'] == 'UP']
    down_genes = [r for r in de_genes if r['regulation'] == 'DOWN']

    print(f"\n--- Summary ---")
    print(f"Total genes tested:     {len(results)}")
    print(f"Differentially expressed: {len(de_genes)}")
    print(f"  Up in tumor:   {len(up_genes)} ({', '.join(r['gene'] for r in up_genes)})")
    print(f"  Down in tumor: {len(down_genes)} ({', '.join(r['gene'] for r in down_genes)})")
    print(f"  Not significant: {len(results) - len(de_genes)}")

    print("\nNote: This uses a simple Welch's t-test. Real DE analysis uses")
    print("specialized tools (DESeq2, edgeR) with better variance estimation.")
