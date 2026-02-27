"""
Problem 92: Sort Genes by Score, Expression, or Position

Sorting biological data is essential for ranking candidate genes,
ordering variants by genomic position, and prioritizing results.
Demonstrates multi-key sorting and custom comparators.
"""

from typing import Optional


def sort_by_expression(
    genes: list[dict],
    descending: bool = True,
) -> list[dict]:
    """Sort genes by expression level.

    Args:
        genes: List of dicts with at least 'gene' and 'expression' keys.
        descending: If True, highest expression first.

    Returns:
        Sorted list of gene dicts.
    """
    return sorted(
        genes,
        key=lambda g: g["expression"],
        reverse=descending,
    )


def sort_by_genomic_position(
    genes: list[dict],
) -> list[dict]:
    """Sort genes by genomic position (chromosome, then start position).

    Handles chromosome naming: chr1 < chr2 < ... < chr22 < chrX < chrY.

    Args:
        genes: List of dicts with 'chrom' and 'start' keys.

    Returns:
        Sorted list.
    """
    chrom_order = {f"chr{i}": i for i in range(1, 23)}
    chrom_order["chrX"] = 23
    chrom_order["chrY"] = 24
    chrom_order["chrM"] = 25

    def sort_key(gene: dict) -> tuple:
        chrom = gene["chrom"]
        order = chrom_order.get(chrom, 99)
        return (order, gene["start"])

    return sorted(genes, key=sort_key)


def sort_by_score(
    genes: list[dict],
    score_field: str = "score",
    descending: bool = True,
) -> list[dict]:
    """Sort genes by a numeric score field.

    Args:
        genes: List of dicts.
        score_field: Name of the score key.
        descending: If True, highest score first.

    Returns:
        Sorted list.
    """
    return sorted(
        genes,
        key=lambda g: g.get(score_field, 0),
        reverse=descending,
    )


def sort_multikey(
    genes: list[dict],
    keys: list[tuple[str, bool]],
) -> list[dict]:
    """Sort by multiple keys with independent ascending/descending per key.

    Uses a stable sort approach: sort by last key first, then second-to-last, etc.

    Args:
        genes: List of dicts.
        keys: List of (field_name, reverse) tuples.
              reverse=True means descending for that field.

    Returns:
        Sorted list.
    """
    result = list(genes)
    # Stable sort: apply keys in reverse order
    for field, reverse in reversed(keys):
        result.sort(key=lambda g: g.get(field, ""), reverse=reverse)
    return result


def rank_genes(
    genes: list[dict],
    score_field: str = "score",
) -> list[dict]:
    """Rank genes by score, adding a 'rank' field.

    Ties receive the same rank (dense ranking).

    Args:
        genes: List of dicts with score_field.
        score_field: Field to rank by.

    Returns:
        List of dicts with added 'rank' field.
    """
    sorted_genes = sorted(
        genes,
        key=lambda g: g[score_field],
        reverse=True,
    )
    ranked = []
    current_rank = 1
    for i, gene in enumerate(sorted_genes):
        if i > 0 and gene[score_field] < sorted_genes[i - 1][score_field]:
            current_rank = i + 1
        gene_copy = dict(gene)
        gene_copy["rank"] = current_rank
        ranked.append(gene_copy)
    return ranked


def top_n_genes(
    genes: list[dict],
    n: int = 10,
    score_field: str = "score",
) -> list[dict]:
    """Get top N genes by score.

    Args:
        genes: List of gene dicts.
        n: Number of top genes.
        score_field: Field to sort by.

    Returns:
        Top N genes sorted by score descending.
    """
    return sorted(
        genes,
        key=lambda g: g.get(score_field, 0),
        reverse=True,
    )[:n]


if __name__ == "__main__":
    # --- Sample gene data ---
    genes = [
        {"gene": "BRCA1", "chrom": "chr17", "start": 43044295, "expression": 45.2, "score": 0.92},
        {"gene": "TP53", "chrom": "chr17", "start": 7668402, "expression": 120.5, "score": 0.98},
        {"gene": "EGFR", "chrom": "chr7", "start": 55019017, "expression": 78.3, "score": 0.85},
        {"gene": "MYC", "chrom": "chr8", "start": 128748315, "expression": 200.1, "score": 0.75},
        {"gene": "KRAS", "chrom": "chr12", "start": 25204789, "expression": 55.0, "score": 0.98},
        {"gene": "BRAF", "chrom": "chr7", "start": 140719327, "expression": 33.7, "score": 0.88},
        {"gene": "PIK3CA", "chrom": "chr3", "start": 179148114, "expression": 67.8, "score": 0.91},
        {"gene": "PTEN", "chrom": "chr10", "start": 87863113, "expression": 95.4, "score": 0.95},
    ]

    # --- Sort by expression ---
    print("=== Sort by Expression (highest first) ===")
    by_expr = sort_by_expression(genes)
    for g in by_expr:
        print(f"  {g['gene']:>8}: expression={g['expression']:.1f}")

    # --- Sort by genomic position ---
    print("\n=== Sort by Genomic Position ===")
    by_pos = sort_by_genomic_position(genes)
    for g in by_pos:
        print(f"  {g['chrom']}:{g['start']:>12,}  {g['gene']}")

    # --- Sort by score ---
    print("\n=== Sort by Score (highest first) ===")
    by_score = sort_by_score(genes)
    for g in by_score:
        print(f"  {g['gene']:>8}: score={g['score']:.2f}")

    # --- Multi-key sort: chromosome asc, then expression desc ---
    print("\n=== Multi-Key Sort (chrom asc, expression desc) ===")
    by_multi = sort_multikey(genes, [("chrom", False), ("expression", True)])
    for g in by_multi:
        print(f"  {g['chrom']} | {g['gene']:>8} | expr={g['expression']:.1f}")

    # --- Rank genes ---
    print("\n=== Gene Ranking by Score ===")
    ranked = rank_genes(genes)
    for g in ranked:
        print(f"  Rank {g['rank']}: {g['gene']:>8} (score={g['score']:.2f})")

    # --- Top N ---
    print("\n=== Top 3 Genes by Expression ===")
    top3 = top_n_genes(genes, n=3, score_field="expression")
    for g in top3:
        print(f"  {g['gene']:>8}: expression={g['expression']:.1f}")
