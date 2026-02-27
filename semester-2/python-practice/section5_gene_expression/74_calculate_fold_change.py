"""
74. Calculate Fold Change Between Two Conditions

Problem:
    Fold change measures how much a gene's expression changes between two
    conditions (e.g., treatment vs control, tumor vs normal). It is one of
    the most fundamental metrics in differential expression analysis.

Biological Context:
    If a drug causes a gene to be expressed 4x more than in untreated cells,
    the fold change is 4.0. Log2 fold change is preferred because it makes
    up- and down-regulation symmetric:
      - FC=2  -> log2FC = +1 (doubled)
      - FC=0.5 -> log2FC = -1 (halved)
    A gene with |log2FC| > 1 (i.e., FC > 2 or FC < 0.5) is often considered
    biologically significant.
"""

import math
from typing import Dict, List, Tuple


def calculate_fold_change(expression: Dict[str, Dict[str, float]],
                          treatment_samples: List[str],
                          control_samples: List[str],
                          pseudocount: float = 0.01) -> Dict[str, Tuple[float, float]]:
    """
    Calculate fold change and log2 fold change for each gene.

    FC = mean(treatment) / mean(control)
    log2FC = log2(FC)

    Args:
        expression: Gene -> {sample: value} dict.
        treatment_samples: Sample names for the treatment condition.
        control_samples: Sample names for the control condition.
        pseudocount: Small value added to avoid division by zero.

    Returns:
        Dict mapping gene -> (fold_change, log2_fold_change).
    """
    results: Dict[str, Tuple[float, float]] = {}

    for gene, values in expression.items():
        # Mean expression in each condition
        treat_mean = sum(values[s] for s in treatment_samples) / len(treatment_samples)
        ctrl_mean = sum(values[s] for s in control_samples) / len(control_samples)

        # Add pseudocount to avoid division by zero
        fc = (treat_mean + pseudocount) / (ctrl_mean + pseudocount)
        log2fc = math.log2(fc)

        results[gene] = (fc, log2fc)

    return results


def classify_regulation(log2fc: float,
                        threshold: float = 1.0) -> str:
    """
    Classify a gene as up-regulated, down-regulated, or unchanged.

    Args:
        log2fc: Log2 fold change value.
        threshold: |log2FC| cutoff for significance (default 1.0 = 2-fold).

    Returns:
        "UP", "DOWN", or "unchanged".
    """
    if log2fc >= threshold:
        return "UP"
    elif log2fc <= -threshold:
        return "DOWN"
    else:
        return "unchanged"


if __name__ == "__main__":
    # Simulated expression data: drug-treated vs untreated cancer cells
    treatment = ["Drug_Rep1", "Drug_Rep2", "Drug_Rep3"]
    control = ["DMSO_Rep1", "DMSO_Rep2", "DMSO_Rep3"]
    all_samples = treatment + control

    expression = {
        "TP53":   {"Drug_Rep1": 95.0, "Drug_Rep2": 88.0, "Drug_Rep3": 92.0,
                   "DMSO_Rep1": 42.0, "DMSO_Rep2": 45.0, "DMSO_Rep3": 40.0},
        "MDM2":   {"Drug_Rep1": 10.0, "Drug_Rep2": 12.0, "Drug_Rep3": 11.0,
                   "DMSO_Rep1": 48.0, "DMSO_Rep2": 50.0, "DMSO_Rep3": 46.0},
        "CDKN1A": {"Drug_Rep1": 80.0, "Drug_Rep2": 75.0, "Drug_Rep3": 82.0,
                   "DMSO_Rep1": 15.0, "DMSO_Rep2": 18.0, "DMSO_Rep3": 16.0},
        "BCL2":   {"Drug_Rep1": 5.0,  "Drug_Rep2": 6.0,  "Drug_Rep3": 4.5,
                   "DMSO_Rep1": 30.0, "DMSO_Rep2": 32.0, "DMSO_Rep3": 28.0},
        "GAPDH":  {"Drug_Rep1": 100.0,"Drug_Rep2": 98.0, "Drug_Rep3": 102.0,
                   "DMSO_Rep1": 99.0, "DMSO_Rep2": 101.0,"DMSO_Rep3": 100.0},
        "ACTB":   {"Drug_Rep1": 120.0,"Drug_Rep2": 118.0,"Drug_Rep3": 122.0,
                   "DMSO_Rep1": 115.0,"DMSO_Rep2": 120.0,"DMSO_Rep3": 118.0},
        "BAX":    {"Drug_Rep1": 55.0, "Drug_Rep2": 60.0, "Drug_Rep3": 58.0,
                   "DMSO_Rep1": 20.0, "DMSO_Rep2": 22.0, "DMSO_Rep3": 19.0},
        "VEGFA":  {"Drug_Rep1": 8.0,  "Drug_Rep2": 7.0,  "Drug_Rep3": 9.0,
                   "DMSO_Rep1": 35.0, "DMSO_Rep2": 38.0, "DMSO_Rep3": 36.0},
    }

    print("=== Fold Change Analysis: Drug vs DMSO Control ===\n")

    # Calculate fold changes
    fc_results = calculate_fold_change(expression, treatment, control)

    # Display results sorted by |log2FC|
    print(f"{'Gene':<10} {'Treat_Mean':>12} {'Ctrl_Mean':>12} {'FC':>8} {'log2FC':>8} {'Status':>12}")
    print("-" * 70)

    sorted_genes = sorted(fc_results.keys(), key=lambda g: abs(fc_results[g][1]), reverse=True)

    for gene in sorted_genes:
        fc, log2fc = fc_results[gene]
        treat_mean = sum(expression[gene][s] for s in treatment) / len(treatment)
        ctrl_mean = sum(expression[gene][s] for s in control) / len(control)
        status = classify_regulation(log2fc, threshold=1.0)
        print(f"{gene:<10} {treat_mean:>12.1f} {ctrl_mean:>12.1f} {fc:>8.2f} {log2fc:>+8.2f} {status:>12}")

    # Summary
    up = sum(1 for g in fc_results if classify_regulation(fc_results[g][1]) == "UP")
    down = sum(1 for g in fc_results if classify_regulation(fc_results[g][1]) == "DOWN")
    unchanged = len(fc_results) - up - down

    print(f"\n--- Summary (|log2FC| > 1.0) ---")
    print(f"  Up-regulated:   {up} genes")
    print(f"  Down-regulated: {down} genes")
    print(f"  Unchanged:      {unchanged} genes")

    print("\nNote: GAPDH and ACTB are housekeeping genes and show ~0 fold change,")
    print("confirming they are stably expressed (good internal controls).")
