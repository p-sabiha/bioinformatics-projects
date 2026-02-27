"""
81. Summarize Expression Per Condition

Problem:
    After grouping samples by condition (treatment, tissue type, time point),
    compute summary statistics (mean, median, standard deviation, min, max)
    for each gene within each condition. This helps understand the central
    tendency and variability of expression.

Biological Context:
    Experimental designs have multiple samples per condition (biological
    replicates). Before comparing conditions, it is important to summarize
    each condition's expression profile and assess variability. High
    variability within a condition may indicate batch effects, sample
    heterogeneity, or poor replicate quality.
"""

import math
import statistics
from typing import Dict, List


def summarize_per_condition(
    expression: Dict[str, Dict[str, float]],
    condition_map: Dict[str, str]
) -> Dict[str, Dict[str, Dict[str, float]]]:
    """
    Compute summary statistics for each gene within each condition.

    Args:
        expression: Gene -> {sample: value} dict.
        condition_map: Sample -> condition mapping (e.g., {"S1": "Control"}).

    Returns:
        Dict of gene -> condition -> {mean, median, stdev, min, max, n}.
    """
    # Group samples by condition
    conditions: Dict[str, List[str]] = {}
    for sample, condition in condition_map.items():
        conditions.setdefault(condition, []).append(sample)

    results: Dict[str, Dict[str, Dict[str, float]]] = {}

    for gene, values in expression.items():
        results[gene] = {}
        for condition, cond_samples in conditions.items():
            cond_values = [values[s] for s in cond_samples if s in values]

            if not cond_values:
                continue

            stats_dict: Dict[str, float] = {
                "mean": statistics.mean(cond_values),
                "median": statistics.median(cond_values),
                "min": min(cond_values),
                "max": max(cond_values),
                "n": float(len(cond_values)),
            }

            if len(cond_values) > 1:
                stats_dict["stdev"] = statistics.stdev(cond_values)
                stats_dict["cv"] = (stats_dict["stdev"] / stats_dict["mean"] * 100
                                     if stats_dict["mean"] != 0 else 0.0)
            else:
                stats_dict["stdev"] = 0.0
                stats_dict["cv"] = 0.0

            results[gene][condition] = stats_dict

    return results


def print_summary_table(summary: Dict[str, Dict[str, Dict[str, float]]],
                        conditions: List[str]) -> None:
    """Print a formatted summary table."""
    header_parts = [f"{'Gene':<10}"]
    for cond in conditions:
        header_parts.append(f"{'Mean':>8} {'SD':>7} {'CV%':>6}")
    header_cond = f"{'':>10}" + "".join(f"{c:^21}" for c in conditions)
    header = "".join(header_parts)

    print(header_cond)
    print(header)
    print("-" * len(header))

    for gene in sorted(summary.keys()):
        row = f"{gene:<10}"
        for cond in conditions:
            if cond in summary[gene]:
                s = summary[gene][cond]
                row += f"{s['mean']:>8.1f} {s['stdev']:>7.2f} {s['cv']:>5.1f}%"
            else:
                row += f"{'N/A':>8} {'N/A':>7} {'N/A':>6}"
        print(row)


if __name__ == "__main__":
    # Expression data: 3 conditions (Control, Drug_A, Drug_B), 3 replicates each
    condition_map = {
        "Ctrl_1": "Control", "Ctrl_2": "Control", "Ctrl_3": "Control",
        "DrugA_1": "Drug_A", "DrugA_2": "Drug_A", "DrugA_3": "Drug_A",
        "DrugB_1": "Drug_B", "DrugB_2": "Drug_B", "DrugB_3": "Drug_B",
    }

    expression = {
        "TP53":   {"Ctrl_1": 40, "Ctrl_2": 42, "Ctrl_3": 38,
                   "DrugA_1": 85, "DrugA_2": 80, "DrugA_3": 88,
                   "DrugB_1": 55, "DrugB_2": 52, "DrugB_3": 58},
        "EGFR":   {"Ctrl_1": 20, "Ctrl_2": 22, "Ctrl_3": 18,
                   "DrugA_1": 15, "DrugA_2": 12, "DrugA_3": 18,
                   "DrugB_1": 60, "DrugB_2": 65, "DrugB_3": 58},
        "MYC":    {"Ctrl_1": 50, "Ctrl_2": 55, "Ctrl_3": 48,
                   "DrugA_1": 20, "DrugA_2": 22, "DrugA_3": 18,
                   "DrugB_1": 45, "DrugB_2": 48, "DrugB_3": 42},
        "PTEN":   {"Ctrl_1": 30, "Ctrl_2": 32, "Ctrl_3": 28,
                   "DrugA_1": 55, "DrugA_2": 58, "DrugA_3": 52,
                   "DrugB_1": 28, "DrugB_2": 30, "DrugB_3": 26},
        "CDKN1A": {"Ctrl_1": 15, "Ctrl_2": 18, "Ctrl_3": 14,
                   "DrugA_1": 70, "DrugA_2": 75, "DrugA_3": 68,
                   "DrugB_1": 25, "DrugB_2": 28, "DrugB_3": 22},
        "BCL2":   {"Ctrl_1": 35, "Ctrl_2": 38, "Ctrl_3": 32,
                   "DrugA_1": 10, "DrugA_2": 12, "DrugA_3": 8,
                   "DrugB_1": 30, "DrugB_2": 32, "DrugB_3": 28},
        "GAPDH":  {"Ctrl_1": 100, "Ctrl_2": 98, "Ctrl_3": 102,
                   "DrugA_1": 99, "DrugA_2": 101, "DrugA_3": 100,
                   "DrugB_1": 98, "DrugB_2": 100, "DrugB_3": 102},
        "VEGFA":  {"Ctrl_1": 10, "Ctrl_2": 8, "Ctrl_3": 12,
                   "DrugA_1": 5,  "DrugA_2": 3, "DrugA_3": 45,
                   "DrugB_1": 40, "DrugB_2": 38, "DrugB_3": 42},
    }

    conditions = ["Control", "Drug_A", "Drug_B"]

    print("=== Expression Summary Per Condition ===\n")

    summary = summarize_per_condition(expression, condition_map)

    # Overview table
    print_summary_table(summary, conditions)

    # Detailed view for selected genes
    print("\n--- Detailed Statistics ---\n")
    for gene in ["TP53", "CDKN1A", "VEGFA"]:
        print(f"Gene: {gene}")
        print(f"  {'Condition':<12} {'Mean':>8} {'Median':>8} {'SD':>8} {'CV%':>7} {'Min':>8} {'Max':>8} {'N':>4}")
        print("  " + "-" * 65)
        for cond in conditions:
            s = summary[gene][cond]
            print(f"  {cond:<12} {s['mean']:>8.1f} {s['median']:>8.1f} "
                  f"{s['stdev']:>8.2f} {s['cv']:>6.1f}% {s['min']:>8.1f} "
                  f"{s['max']:>8.1f} {int(s['n']):>4}")
        print()

    # Flag genes with high variability
    print("--- High Variability Genes (CV > 30% in any condition) ---")
    for gene in summary:
        for cond in conditions:
            if cond in summary[gene] and summary[gene][cond]["cv"] > 30:
                s = summary[gene][cond]
                print(f"  {gene} in {cond}: CV = {s['cv']:.1f}% "
                      f"(mean={s['mean']:.1f}, sd={s['stdev']:.2f})")

    print("\nNote: High CV in VEGFA/Drug_A (one replicate is an outlier at 45)")
    print("suggests possible batch effect or measurement error in DrugA_3.")
