"""
80. Handle Missing Expression Values

Problem:
    Expression datasets often have missing values (NaN, empty cells) due to
    technical failures, low-quality reads, or measurement below detection
    limits. These must be handled before analysis.

Biological Context:
    Missing values in expression data can arise from:
    - Failed hybridization spots (microarrays)
    - Genes with zero reads in some samples (RNA-seq, sometimes set to NA)
    - Filtered/flagged low-quality measurements
    Common strategies: remove genes/samples with too many missing values,
    or impute using mean, median, or k-nearest neighbor approaches.
"""

import statistics
from typing import Dict, List, Optional, Tuple


# We represent missing values as None
ExprValue = Optional[float]


def count_missing(expression: Dict[str, Dict[str, ExprValue]],
                  samples: List[str]) -> Tuple[Dict[str, int], Dict[str, int]]:
    """
    Count missing values per gene and per sample.

    Args:
        expression: Gene -> {sample: value or None}.
        samples: List of sample names.

    Returns:
        (missing_per_gene, missing_per_sample) dicts.
    """
    missing_per_gene: Dict[str, int] = {}
    missing_per_sample: Dict[str, int] = {s: 0 for s in samples}

    for gene, values in expression.items():
        count = 0
        for s in samples:
            if values.get(s) is None:
                count += 1
                missing_per_sample[s] += 1
        missing_per_gene[gene] = count

    return missing_per_gene, missing_per_sample


def remove_high_missing(expression: Dict[str, Dict[str, ExprValue]],
                        samples: List[str],
                        max_missing_frac: float = 0.5) -> Dict[str, Dict[str, ExprValue]]:
    """
    Remove genes where the fraction of missing values exceeds threshold.

    Args:
        expression: Gene -> {sample: value or None}.
        samples: List of sample names.
        max_missing_frac: Maximum fraction of missing values allowed.

    Returns:
        Filtered expression dict.
    """
    filtered = {}
    n_samples = len(samples)

    for gene, values in expression.items():
        n_missing = sum(1 for s in samples if values.get(s) is None)
        if n_missing / n_samples <= max_missing_frac:
            filtered[gene] = values

    return filtered


def impute_mean(expression: Dict[str, Dict[str, ExprValue]],
                samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Replace missing values with the mean of available values for that gene.

    Args:
        expression: Gene -> {sample: value or None}.
        samples: List of sample names.

    Returns:
        Expression dict with no missing values (all floats).
    """
    imputed: Dict[str, Dict[str, float]] = {}

    for gene, values in expression.items():
        available = [values[s] for s in samples if values.get(s) is not None]
        gene_mean = statistics.mean(available) if available else 0.0

        imputed[gene] = {}
        for s in samples:
            if values.get(s) is not None:
                imputed[gene][s] = values[s]
            else:
                imputed[gene][s] = gene_mean

    return imputed


def impute_median(expression: Dict[str, Dict[str, ExprValue]],
                  samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Replace missing values with the median of available values for that gene.
    Median is more robust to outliers than mean.
    """
    imputed: Dict[str, Dict[str, float]] = {}

    for gene, values in expression.items():
        available = [values[s] for s in samples if values.get(s) is not None]
        gene_median = statistics.median(available) if available else 0.0

        imputed[gene] = {}
        for s in samples:
            if values.get(s) is not None:
                imputed[gene][s] = values[s]
            else:
                imputed[gene][s] = gene_median

    return imputed


def impute_zero(expression: Dict[str, Dict[str, ExprValue]],
                samples: List[str]) -> Dict[str, Dict[str, float]]:
    """
    Replace missing values with zero.
    Appropriate when missing = below detection limit.
    """
    imputed: Dict[str, Dict[str, float]] = {}

    for gene, values in expression.items():
        imputed[gene] = {}
        for s in samples:
            imputed[gene][s] = values[s] if values.get(s) is not None else 0.0

    return imputed


def impute_knn_simple(expression: Dict[str, Dict[str, ExprValue]],
                      samples: List[str],
                      k: int = 3) -> Dict[str, Dict[str, float]]:
    """
    Simple k-nearest-neighbor imputation: for a missing value in gene G
    and sample S, find the k genes most similar to G (based on available
    values) and use their mean value in sample S.

    This is a simplified version of the KNN imputation used in practice.
    """
    genes = list(expression.keys())

    # Pre-compute gene vectors (with None for missing)
    gene_vectors = {g: [expression[g].get(s) for s in samples] for g in genes}

    imputed: Dict[str, Dict[str, float]] = {}

    for gene in genes:
        imputed[gene] = {}
        for si, s in enumerate(samples):
            if expression[gene].get(s) is not None:
                imputed[gene][s] = expression[gene][s]
            else:
                # Find k nearest genes that have a value for this sample
                distances = []
                for other_gene in genes:
                    if other_gene == gene:
                        continue
                    if gene_vectors[other_gene][si] is None:
                        continue

                    # Distance based on shared non-missing positions
                    shared = []
                    for j in range(len(samples)):
                        v1 = gene_vectors[gene][j]
                        v2 = gene_vectors[other_gene][j]
                        if v1 is not None and v2 is not None:
                            shared.append((v1 - v2) ** 2)

                    if shared:
                        dist = (sum(shared) / len(shared)) ** 0.5
                        distances.append((dist, other_gene))

                distances.sort(key=lambda x: x[0])
                neighbors = distances[:k]

                if neighbors:
                    imputed[gene][s] = statistics.mean(
                        expression[ng][s] for _, ng in neighbors
                    )
                else:
                    # Fallback to gene mean
                    available = [expression[gene][ss] for ss in samples
                                 if expression[gene].get(ss) is not None]
                    imputed[gene][s] = statistics.mean(available) if available else 0.0

    return imputed


if __name__ == "__main__":
    samples = ["S1", "S2", "S3", "S4", "S5", "S6"]

    # Expression data with missing values (None)
    expression: Dict[str, Dict[str, ExprValue]] = {
        "TP53":   {"S1": 45.0, "S2": 42.0, "S3": None,  "S4": 48.0, "S5": 44.0, "S6": 46.0},
        "EGFR":   {"S1": 80.0, "S2": None,  "S3": 85.0, "S4": 78.0, "S5": None,  "S6": 82.0},
        "MYC":    {"S1": 30.0, "S2": 32.0, "S3": 28.0, "S4": 35.0, "S5": 31.0, "S6": 33.0},
        "PTEN":   {"S1": None,  "S2": None,  "S3": None,  "S4": None,  "S5": 20.0, "S6": 22.0},
        "BRCA1":  {"S1": 15.0, "S2": 14.0, "S3": None,  "S4": 16.0, "S5": 13.0, "S6": None},
        "CDH1":   {"S1": 25.0, "S2": 28.0, "S3": 24.0, "S4": None,  "S5": 26.0, "S6": 27.0},
        "VEGFA":  {"S1": None,  "S2": None,  "S3": None,  "S4": None,  "S5": None,  "S6": None},
        "GAPDH":  {"S1": 100.0,"S2": 98.0, "S3": 102.0,"S4": 99.0, "S5": 101.0,"S6": 100.0},
    }

    print("=== Handling Missing Expression Values ===\n")

    # Show original data
    print("Original data (None = missing):")
    print(f"{'Gene':<10}", end="")
    for s in samples:
        print(f"{s:>10}", end="")
    print(f"{'#Missing':>10}")
    print("-" * (10 + 10 * len(samples) + 10))

    for gene in expression:
        print(f"{gene:<10}", end="")
        for s in samples:
            v = expression[gene].get(s)
            print(f"{'NA':>10}" if v is None else f"{v:>10.1f}", end="")
        n_miss = sum(1 for s in samples if expression[gene].get(s) is None)
        print(f"{n_miss:>10}")

    # Count missing
    miss_gene, miss_sample = count_missing(expression, samples)
    print(f"\nMissing per sample: {miss_sample}")
    total_cells = len(expression) * len(samples)
    total_missing = sum(miss_gene.values())
    print(f"Total missing: {total_missing}/{total_cells} ({total_missing/total_cells:.1%})")

    # Step 1: Remove genes with >50% missing
    print("\n--- Step 1: Remove genes with >50% missing ---")
    filtered = remove_high_missing(expression, samples, max_missing_frac=0.5)
    removed = [g for g in expression if g not in filtered]
    print(f"Removed {len(removed)} genes: {', '.join(removed)}")
    print(f"Remaining: {len(filtered)} genes")

    # Step 2: Impute remaining missing values
    print("\n--- Step 2: Imputation Comparison ---")
    methods = {
        "Zero":   impute_zero(filtered, samples),
        "Mean":   impute_mean(filtered, samples),
        "Median": impute_median(filtered, samples),
        "KNN":    impute_knn_simple(filtered, samples, k=2),
    }

    # Show imputed values for genes that had missing data
    genes_with_missing = [g for g in filtered if miss_gene[g] > 0]

    for gene in genes_with_missing:
        print(f"\n  {gene} (originally missing in: ", end="")
        missing_samples = [s for s in samples if filtered[gene].get(s) is None]
        print(f"{', '.join(missing_samples)})")

        print(f"    {'Method':<10}", end="")
        for s in missing_samples:
            print(f"{s:>10}", end="")
        print()

        for method_name, imputed_data in methods.items():
            print(f"    {method_name:<10}", end="")
            for s in missing_samples:
                print(f"{imputed_data[gene][s]:>10.1f}", end="")
            print()

    print("\n--- Recommendation ---")
    print("  - Use MEAN imputation for roughly symmetric distributions")
    print("  - Use MEDIAN imputation when outliers are present")
    print("  - Use KNN for more sophisticated imputation (preserves gene relationships)")
    print("  - Use ZERO when missing means 'below detection limit'")
    print("  - Always report the number of imputed values in your analysis")
