"""
85. Prepare Data for Downstream Analysis

Problem:
    Before performing clustering, PCA, or machine learning on expression
    data, several transformations are needed:
    1. Log transformation (to reduce skewness and stabilize variance)
    2. Z-score normalization (to make genes comparable regardless of
       absolute expression level)
    3. Mean centering and scaling

Biological Context:
    Raw expression values span orders of magnitude (some genes at 10, others
    at 100,000). Without transformation:
    - Highly expressed genes dominate distance calculations
    - Variance is proportional to mean (heteroscedasticity)
    - Statistical tests lose power

    Log2 transformation is standard for expression data. Z-score normalization
    (per gene) centers each gene at mean=0 and std=1, making all genes
    contribute equally to downstream analyses like PCA and clustering.
"""

import math
import statistics
from typing import Dict, List, Tuple


def log2_transform(expression: Dict[str, Dict[str, float]],
                   samples: List[str],
                   pseudocount: float = 1.0) -> Dict[str, Dict[str, float]]:
    """
    Apply log2(value + pseudocount) transformation.

    The pseudocount avoids log(0) and is typically 1 for count data
    or a smaller value for normalized data.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.
        pseudocount: Value added before taking log.

    Returns:
        Log2-transformed expression dict.
    """
    transformed: Dict[str, Dict[str, float]] = {}
    for gene, values in expression.items():
        transformed[gene] = {}
        for s in samples:
            transformed[gene][s] = math.log2(values[s] + pseudocount)
    return transformed


def zscore_normalize(expression: Dict[str, Dict[str, float]],
                     samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Z-score normalize each gene across samples.

    z = (value - mean) / std

    After normalization, each gene has mean ~0 and std ~1.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.

    Returns:
        Z-score normalized expression dict.
    """
    normalized: Dict[str, Dict[str, float]] = {}

    for gene, values in expression.items():
        vals = [values[s] for s in samples]
        mean_val = statistics.mean(vals)
        std_val = statistics.stdev(vals) if len(vals) > 1 else 1.0

        normalized[gene] = {}
        for s in samples:
            if std_val > 0:
                normalized[gene][s] = (values[s] - mean_val) / std_val
            else:
                normalized[gene][s] = 0.0

    return normalized


def mean_center(expression: Dict[str, Dict[str, float]],
                samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Mean-center each gene (subtract mean, keep original scale).

    After centering, each gene has mean = 0 but variance is preserved.
    This is useful when you want to see relative changes without
    rescaling.
    """
    centered: Dict[str, Dict[str, float]] = {}

    for gene, values in expression.items():
        vals = [values[s] for s in samples]
        mean_val = statistics.mean(vals)
        centered[gene] = {s: values[s] - mean_val for s in samples}

    return centered


def quantile_normalize_simple(expression: Dict[str, Dict[str, float]],
                              samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Simple quantile normalization: within each sample, replace values
    with their rank-based quantile scores.

    This makes the distribution of values identical across all samples.
    """
    genes = list(expression.keys())
    n_genes = len(genes)

    # For each sample, rank the genes
    normalized: Dict[str, Dict[str, float]] = {g: {} for g in genes}

    # Compute reference distribution (average of sorted values per sample)
    sorted_per_sample = []
    for s in samples:
        vals = [(expression[g][s], g) for g in genes]
        vals.sort(key=lambda x: x[0])
        sorted_per_sample.append(vals)

    # Average value at each rank position
    avg_at_rank = []
    for rank in range(n_genes):
        avg = statistics.mean(sorted_per_sample[si][rank][0]
                              for si in range(len(samples)))
        avg_at_rank.append(avg)

    # Assign average values based on rank
    for si, s in enumerate(samples):
        for rank in range(n_genes):
            gene = sorted_per_sample[si][rank][1]
            normalized[gene][s] = avg_at_rank[rank]

    return normalized


def prepare_full_pipeline(expression: Dict[str, Dict[str, float]],
                          samples: List[str],
                          min_mean: float = 1.0,
                          pseudocount: float = 1.0) -> Tuple[
                              Dict[str, Dict[str, float]],
                              Dict[str, Dict[str, float]],
                              Dict[str, Dict[str, float]]]:
    """
    Full preprocessing pipeline:
    1. Filter low-expressed genes
    2. Log2 transform
    3. Z-score normalize

    Args:
        expression: Raw expression data.
        samples: Sample names.
        min_mean: Minimum mean expression to keep a gene.
        pseudocount: Pseudocount for log transformation.

    Returns:
        Tuple of (filtered, log_transformed, z_scored) dicts.
    """
    # Step 1: Filter
    filtered = {}
    for gene, values in expression.items():
        mean_val = statistics.mean(values[s] for s in samples)
        if mean_val >= min_mean:
            filtered[gene] = values

    # Step 2: Log2 transform
    log_transformed = log2_transform(filtered, samples, pseudocount)

    # Step 3: Z-score normalize
    z_scored = zscore_normalize(log_transformed, samples)

    return filtered, log_transformed, z_scored


def print_transformation_comparison(expression: Dict[str, Dict[str, float]],
                                     log_data: Dict[str, Dict[str, float]],
                                     z_data: Dict[str, Dict[str, float]],
                                     samples: List[str],
                                     genes: List[str]) -> None:
    """Print a comparison of raw, log-transformed, and z-scored values."""
    for gene in genes:
        print(f"\n  {gene}:")
        print(f"    {'Sample':<10} {'Raw':>10} {'Log2':>10} {'Z-score':>10}")
        print(f"    {'-'*42}")
        for s in samples:
            raw = expression[gene][s]
            log_v = log_data[gene][s]
            z_v = z_data[gene][s]
            print(f"    {s:<10} {raw:>10.1f} {log_v:>10.2f} {z_v:>+10.2f}")

        # Stats
        raw_vals = [expression[gene][s] for s in samples]
        z_vals = [z_data[gene][s] for s in samples]
        print(f"    {'Mean':<10} {statistics.mean(raw_vals):>10.1f} "
              f"{statistics.mean(log_data[gene][s] for s in samples):>10.2f} "
              f"{statistics.mean(z_vals):>10.2f}")
        print(f"    {'SD':<10} {statistics.stdev(raw_vals):>10.1f} "
              f"{statistics.stdev(log_data[gene][s] for s in samples):>10.2f} "
              f"{statistics.stdev(z_vals):>10.2f}")


if __name__ == "__main__":
    # Raw count-like expression data (wide range of values)
    samples = ["Tumor_1", "Tumor_2", "Tumor_3", "Normal_1", "Normal_2", "Normal_3"]

    expression = {
        "ALB":    {"Tumor_1": 5,    "Tumor_2": 8,    "Tumor_3": 3,
                   "Normal_1": 5200,"Normal_2": 4800,"Normal_3": 5100},
        "EGFR":   {"Tumor_1": 850,  "Tumor_2": 920,  "Tumor_3": 780,
                   "Normal_1": 120, "Normal_2": 130, "Normal_3": 110},
        "MYC":    {"Tumor_1": 600,  "Tumor_2": 650,  "Tumor_3": 580,
                   "Normal_1": 200, "Normal_2": 220, "Normal_3": 190},
        "PTEN":   {"Tumor_1": 50,   "Tumor_2": 60,   "Tumor_3": 45,
                   "Normal_1": 350, "Normal_2": 380, "Normal_3": 320},
        "GAPDH":  {"Tumor_1": 8000, "Tumor_2": 8200, "Tumor_3": 7800,
                   "Normal_1": 7900,"Normal_2": 8100,"Normal_3": 8000},
        "RPS27A": {"Tumor_1": 12000,"Tumor_2": 11500,"Tumor_3": 12200,
                   "Normal_1": 11800,"Normal_2": 12100,"Normal_3": 11900},
        "OR7D4":  {"Tumor_1": 0,    "Tumor_2": 0,    "Tumor_3": 1,
                   "Normal_1": 0,   "Normal_2": 0,   "Normal_3": 0},
        "TSPY1":  {"Tumor_1": 0,    "Tumor_2": 0,    "Tumor_3": 0,
                   "Normal_1": 0,   "Normal_2": 0,   "Normal_3": 0},
    }

    print("=== Prepare Data for Downstream Analysis ===\n")

    # Show raw data statistics
    print("--- Raw Data Overview ---")
    print(f"{'Gene':<10} {'Mean':>10} {'SD':>10} {'Min':>10} {'Max':>10} {'Range':>12}")
    print("-" * 64)
    for gene in expression:
        vals = [expression[gene][s] for s in samples]
        mean_v = statistics.mean(vals)
        std_v = statistics.stdev(vals) if len(vals) > 1 else 0
        print(f"{gene:<10} {mean_v:>10.1f} {std_v:>10.1f} "
              f"{min(vals):>10.1f} {max(vals):>10.1f} {max(vals)-min(vals):>12.1f}")

    print("\nProblem: Values range from 0 to 12,200 -- highly expressed genes")
    print("will dominate any distance-based analysis!\n")

    # Run full pipeline
    filtered, log_data, z_data = prepare_full_pipeline(
        expression, samples, min_mean=1.0, pseudocount=1.0
    )

    print(f"--- Step 1: Filter (mean >= 1.0) ---")
    removed = [g for g in expression if g not in filtered]
    print(f"  Removed {len(removed)} gene(s): {', '.join(removed)}")
    print(f"  Remaining: {len(filtered)} genes\n")

    # Show transformation comparison
    print("--- Step 2 & 3: Log2 Transform + Z-Score ---")
    show_genes = ["ALB", "EGFR", "GAPDH", "PTEN"]
    print_transformation_comparison(filtered, log_data, z_data, samples, show_genes)

    # Post-transformation statistics
    print("\n\n--- Post-Transformation Statistics (Z-scored) ---")
    print(f"{'Gene':<10} {'Mean':>10} {'SD':>10} {'Min':>10} {'Max':>10}")
    print("-" * 50)
    for gene in z_data:
        vals = [z_data[gene][s] for s in samples]
        print(f"{gene:<10} {statistics.mean(vals):>10.4f} {statistics.stdev(vals):>10.4f} "
              f"{min(vals):>10.2f} {max(vals):>10.2f}")

    print("\nAfter z-scoring: all genes have mean~0 and SD~1.")
    print("Now every gene contributes equally to clustering/PCA.\n")

    # Quantile normalization
    print("--- Bonus: Quantile Normalization ---")
    qn = quantile_normalize_simple(filtered, samples)
    print(f"{'Gene':<10}", end="")
    for s in samples:
        print(f"{s:>12}", end="")
    print()
    for gene in list(qn.keys())[:5]:
        print(f"{gene:<10}", end="")
        for s in samples:
            print(f"{qn[gene][s]:>12.1f}", end="")
        print()

    print("\nSample distributions after quantile normalization are identical.")

    # Summary of what to use when
    print("\n--- Quick Reference: Which Transform When ---")
    print("  Log2 transform:           Standard for count data (RNA-seq)")
    print("  Z-score (per gene):       Before PCA, clustering, heatmaps")
    print("  Mean centering:           When you want relative changes only")
    print("  Quantile normalization:   When sample distributions must match")
    print("  CPM/RPKM/TPM:            For comparing across samples (see #72)")
