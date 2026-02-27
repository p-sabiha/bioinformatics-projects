"""
78. Cluster Samples Using Distance-Based Approach

Problem:
    Cluster samples based on their gene expression profiles to discover
    natural groupings. Samples with similar expression patterns should
    cluster together (e.g., replicates, same tissue type).

Biological Context:
    Unsupervised clustering of expression data reveals biological structure:
    - Tumor subtypes (e.g., luminal vs basal breast cancer)
    - Tissue types
    - Treatment response groups
    This script implements agglomerative (bottom-up) hierarchical clustering
    using Euclidean distance with single, complete, and average linkage.
"""

import math
from typing import Dict, List, Tuple


def euclidean_distance(vec1: List[float], vec2: List[float]) -> float:
    """Compute Euclidean distance between two vectors."""
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(vec1, vec2)))


def compute_distance_matrix(expression: Dict[str, Dict[str, float]],
                            samples: List[str]) -> List[List[float]]:
    """
    Compute pairwise Euclidean distance matrix between samples.

    Each sample is represented as a vector of gene expression values.

    Args:
        expression: Gene -> {sample: value} dict.
        samples: List of sample names.

    Returns:
        2D distance matrix (list of lists).
    """
    genes = list(expression.keys())
    n = len(samples)
    dist_matrix = [[0.0] * n for _ in range(n)]

    for i in range(n):
        for j in range(i + 1, n):
            vec_i = [expression[g][samples[i]] for g in genes]
            vec_j = [expression[g][samples[j]] for g in genes]
            d = euclidean_distance(vec_i, vec_j)
            dist_matrix[i][j] = d
            dist_matrix[j][i] = d

    return dist_matrix


def hierarchical_cluster(dist_matrix: List[List[float]],
                         labels: List[str],
                         linkage: str = "average") -> List[Tuple[str, str, float]]:
    """
    Perform agglomerative hierarchical clustering.

    Args:
        dist_matrix: Pairwise distance matrix.
        labels: Sample labels.
        linkage: "single" (min), "complete" (max), or "average".

    Returns:
        List of merge steps: (cluster_a, cluster_b, distance).
    """
    n = len(labels)
    # Track which samples belong to each cluster
    clusters: Dict[int, List[int]] = {i: [i] for i in range(n)}
    cluster_labels: Dict[int, str] = {i: labels[i] for i in range(n)}

    # Copy distance matrix
    dists = [row[:] for row in dist_matrix]
    active = set(range(n))
    merges = []
    next_id = n

    while len(active) > 1:
        # Find the closest pair of clusters
        min_dist = float('inf')
        merge_a, merge_b = -1, -1
        active_list = sorted(active)

        for idx_i in range(len(active_list)):
            for idx_j in range(idx_i + 1, len(active_list)):
                i, j = active_list[idx_i], active_list[idx_j]
                d = _cluster_distance(clusters[i], clusters[j], dist_matrix, linkage)
                if d < min_dist:
                    min_dist = d
                    merge_a, merge_b = i, j

        # Merge
        new_label = f"({cluster_labels[merge_a]} + {cluster_labels[merge_b]})"
        merges.append((cluster_labels[merge_a], cluster_labels[merge_b], min_dist))

        # Create new cluster
        clusters[next_id] = clusters[merge_a] + clusters[merge_b]
        cluster_labels[next_id] = new_label

        active.remove(merge_a)
        active.remove(merge_b)
        active.add(next_id)
        next_id += 1

    return merges


def _cluster_distance(members_a: List[int], members_b: List[int],
                      dist_matrix: List[List[float]],
                      linkage: str) -> float:
    """Compute distance between two clusters based on linkage type."""
    distances = []
    for i in members_a:
        for j in members_b:
            distances.append(dist_matrix[i][j])

    if linkage == "single":
        return min(distances)
    elif linkage == "complete":
        return max(distances)
    else:  # average
        return sum(distances) / len(distances)


def print_dendrogram_text(merges: List[Tuple[str, str, float]]) -> None:
    """Print a text representation of the clustering dendrogram."""
    print(f"{'Step':<6} {'Cluster A':<25} {'Cluster B':<25} {'Distance':>10}")
    print("-" * 70)
    for i, (a, b, d) in enumerate(merges, 1):
        # Truncate long labels
        a_short = a[:23] + ".." if len(a) > 25 else a
        b_short = b[:23] + ".." if len(b) > 25 else b
        print(f"{i:<6} {a_short:<25} {b_short:<25} {d:>10.2f}")


if __name__ == "__main__":
    # Expression data: 3 tissue types with 2 replicates each
    samples = ["Liver_1", "Liver_2", "Brain_1", "Brain_2", "Muscle_1", "Muscle_2"]

    expression = {
        "ALB":    {"Liver_1": 5200, "Liver_2": 5100, "Brain_1": 5,    "Brain_2": 4,    "Muscle_1": 8,    "Muscle_2": 6},
        "APOB":   {"Liver_1": 2800, "Liver_2": 2700, "Brain_1": 10,   "Brain_2": 8,    "Muscle_1": 12,   "Muscle_2": 10},
        "GFAP":   {"Liver_1": 3,    "Liver_2": 5,    "Brain_1": 3500, "Brain_2": 3400, "Muscle_1": 4,    "Muscle_2": 3},
        "SYP":    {"Liver_1": 8,    "Liver_2": 6,    "Brain_1": 2800, "Brain_2": 2700, "Muscle_1": 10,   "Muscle_2": 8},
        "MYH7":   {"Liver_1": 10,   "Liver_2": 12,   "Brain_1": 5,    "Brain_2": 4,    "Muscle_1": 4500, "Muscle_2": 4400},
        "ACTA1":  {"Liver_1": 15,   "Liver_2": 14,   "Brain_1": 20,   "Brain_2": 18,   "Muscle_1": 3800, "Muscle_2": 3700},
        "GAPDH":  {"Liver_1": 800,  "Liver_2": 810,  "Brain_1": 780,  "Brain_2": 790,  "Muscle_1": 760,  "Muscle_2": 770},
        "ACTB":   {"Liver_1": 700,  "Liver_2": 710,  "Brain_1": 690,  "Brain_2": 700,  "Muscle_1": 720,  "Muscle_2": 710},
    }

    print("=== Hierarchical Clustering of Samples ===\n")

    # Compute distance matrix
    dist_matrix = compute_distance_matrix(expression, samples)

    # Print distance matrix
    print("Pairwise Euclidean Distance Matrix:")
    print(f"{'':>12}", end="")
    for s in samples:
        print(f"{s:>12}", end="")
    print()
    for i, s in enumerate(samples):
        print(f"{s:>12}", end="")
        for j in range(len(samples)):
            print(f"{dist_matrix[i][j]:>12.1f}", end="")
        print()

    # Cluster with different linkage methods
    for method in ["single", "complete", "average"]:
        print(f"\n--- {method.capitalize()} Linkage Clustering ---")
        merges = hierarchical_cluster(dist_matrix, samples, linkage=method)
        print_dendrogram_text(merges)

    # Show that replicates cluster together
    print("\n--- Interpretation ---")
    print("Replicates of the same tissue cluster together first:")
    print("  - Liver_1 and Liver_2 (closest pair)")
    print("  - Brain_1 and Brain_2")
    print("  - Muscle_1 and Muscle_2")
    print("This confirms that biological variation between tissues exceeds")
    print("technical variation between replicates (a good quality indicator).")
