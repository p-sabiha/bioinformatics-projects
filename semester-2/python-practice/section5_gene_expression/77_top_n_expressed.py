"""
77. Find Top N Expressed Genes Across Samples

Problem:
    Identify the most highly expressed genes across all samples or within
    specific conditions. This is useful for understanding which biological
    processes dominate a tissue or cell type.

Biological Context:
    The most highly expressed genes in a sample reveal its identity and
    function. For example:
    - Liver tissue: high expression of albumin (ALB), apolipoproteins
    - Muscle: high expression of myosin, actin
    - Tumors: often show high expression of proliferation genes (MKI67, MCM2)
    Identifying these helps validate sample quality and understand biology.
"""

import statistics
from typing import Dict, List, Tuple


def top_n_by_mean(expression: Dict[str, Dict[str, float]],
                  samples: List[str],
                  n: int = 10) -> List[Tuple[str, float]]:
    """
    Find top N genes by mean expression across specified samples.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names to consider.
        n: Number of top genes to return.

    Returns:
        List of (gene, mean_expression) tuples, sorted descending.
    """
    gene_means = []
    for gene, values in expression.items():
        mean_val = statistics.mean(values[s] for s in samples)
        gene_means.append((gene, mean_val))

    gene_means.sort(key=lambda x: x[1], reverse=True)
    return gene_means[:n]


def top_n_by_max(expression: Dict[str, Dict[str, float]],
                 samples: List[str],
                 n: int = 10) -> List[Tuple[str, float, str]]:
    """
    Find top N genes by their maximum expression value in any sample.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names to consider.
        n: Number of top genes to return.

    Returns:
        List of (gene, max_value, sample_with_max) tuples.
    """
    gene_maxes = []
    for gene, values in expression.items():
        max_val = -1.0
        max_sample = ""
        for s in samples:
            if values[s] > max_val:
                max_val = values[s]
                max_sample = s
        gene_maxes.append((gene, max_val, max_sample))

    gene_maxes.sort(key=lambda x: x[1], reverse=True)
    return gene_maxes[:n]


def top_n_per_sample(expression: Dict[str, Dict[str, float]],
                     samples: List[str],
                     n: int = 5) -> Dict[str, List[Tuple[str, float]]]:
    """
    Find top N genes for each individual sample.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        n: Number of top genes per sample.

    Returns:
        Dict mapping sample -> [(gene, value), ...] sorted descending.
    """
    result = {}
    for sample in samples:
        sample_genes = [(gene, values[sample]) for gene, values in expression.items()]
        sample_genes.sort(key=lambda x: x[1], reverse=True)
        result[sample] = sample_genes[:n]
    return result


if __name__ == "__main__":
    # Simulated expression data for different tissue-related genes
    samples = ["Liver_1", "Liver_2", "Muscle_1", "Muscle_2", "Brain_1", "Brain_2"]
    expression = {
        "ALB":    {"Liver_1": 5200, "Liver_2": 5400, "Muscle_1": 5,    "Muscle_2": 4,    "Brain_1": 2,    "Brain_2": 3},
        "APOB":   {"Liver_1": 2800, "Liver_2": 3000, "Muscle_1": 10,   "Muscle_2": 8,    "Brain_1": 5,    "Brain_2": 6},
        "CYP3A4": {"Liver_1": 1500, "Liver_2": 1600, "Muscle_1": 2,    "Muscle_2": 3,    "Brain_1": 1,    "Brain_2": 1},
        "MYH7":   {"Liver_1": 8,    "Liver_2": 10,   "Muscle_1": 4500, "Muscle_2": 4800, "Brain_1": 3,    "Brain_2": 2},
        "ACTA1":  {"Liver_1": 15,   "Liver_2": 12,   "Muscle_1": 3800, "Muscle_2": 4000, "Brain_1": 20,   "Brain_2": 18},
        "TTN":    {"Liver_1": 3,    "Liver_2": 5,    "Muscle_1": 3200, "Muscle_2": 3500, "Brain_1": 1,    "Brain_2": 2},
        "GFAP":   {"Liver_1": 2,    "Liver_2": 1,    "Muscle_1": 3,    "Muscle_2": 2,    "Brain_1": 3500, "Brain_2": 3300},
        "SYP":    {"Liver_1": 5,    "Liver_2": 4,    "Muscle_1": 8,    "Muscle_2": 6,    "Brain_1": 2800, "Brain_2": 2900},
        "NEFL":   {"Liver_1": 1,    "Liver_2": 2,    "Muscle_1": 4,    "Muscle_2": 3,    "Brain_1": 2200, "Brain_2": 2400},
        "GAPDH":  {"Liver_1": 800,  "Liver_2": 820,  "Muscle_1": 750,  "Muscle_2": 780,  "Brain_1": 770,  "Brain_2": 790},
        "ACTB":   {"Liver_1": 700,  "Liver_2": 720,  "Muscle_1": 900,  "Muscle_2": 880,  "Brain_1": 680,  "Brain_2": 710},
        "MKI67":  {"Liver_1": 35,   "Liver_2": 40,   "Muscle_1": 15,   "Muscle_2": 12,   "Brain_1": 8,    "Brain_2": 10},
        "TP53":   {"Liver_1": 45,   "Liver_2": 50,   "Muscle_1": 42,   "Muscle_2": 48,   "Brain_1": 40,   "Brain_2": 44},
        "RPS27A": {"Liver_1": 950,  "Liver_2": 980,  "Muscle_1": 920,  "Muscle_2": 940,  "Brain_1": 960,  "Brain_2": 970},
        "EEF1A1": {"Liver_1": 1100, "Liver_2": 1050, "Muscle_1": 1080, "Muscle_2": 1020, "Brain_1": 1060, "Brain_2": 1040},
    }

    print("=== Top N Expressed Genes ===\n")

    # Top 10 by mean across all samples
    print("--- Top 10 Genes by Mean Expression (All Samples) ---")
    top_mean = top_n_by_mean(expression, samples, n=10)
    print(f"{'Rank':<6} {'Gene':<10} {'Mean Expr':>12}")
    print("-" * 30)
    for i, (gene, mean_val) in enumerate(top_mean, 1):
        print(f"{i:<6} {gene:<10} {mean_val:>12.1f}")

    # Top 10 by max value
    print("\n--- Top 10 Genes by Maximum Expression ---")
    top_max = top_n_by_max(expression, samples, n=10)
    print(f"{'Rank':<6} {'Gene':<10} {'Max Value':>12} {'Sample':>12}")
    print("-" * 44)
    for i, (gene, max_val, sample) in enumerate(top_max, 1):
        print(f"{i:<6} {gene:<10} {max_val:>12.1f} {sample:>12}")

    # Top 3 per sample
    print("\n--- Top 3 Genes Per Sample ---")
    per_sample = top_n_per_sample(expression, samples, n=3)
    for sample, genes in per_sample.items():
        gene_list = ", ".join(f"{g}({v:.0f})" for g, v in genes)
        print(f"  {sample:<12}: {gene_list}")

    # Top genes per tissue type
    print("\n--- Top 5 Per Tissue (by mean of replicates) ---")
    tissues = {
        "Liver":  ["Liver_1", "Liver_2"],
        "Muscle": ["Muscle_1", "Muscle_2"],
        "Brain":  ["Brain_1", "Brain_2"],
    }
    for tissue, tissue_samples in tissues.items():
        top = top_n_by_mean(expression, tissue_samples, n=5)
        gene_list = ", ".join(f"{g}({v:.0f})" for g, v in top)
        print(f"  {tissue:<8}: {gene_list}")

    print("\nNotice: Tissue-specific genes (ALB in liver, MYH7 in muscle,")
    print("GFAP in brain) dominate their respective tissues, while")
    print("housekeeping genes (EEF1A1, RPS27A, GAPDH) are high everywhere.")
