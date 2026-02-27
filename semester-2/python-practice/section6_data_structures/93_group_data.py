"""
Problem 93: Group Data by Gene, Sample, or Chromosome

Grouping operations are core to bioinformatics analysis:
- Group variants by gene to see mutation burden per gene
- Group expression values by sample for QC
- Group features by chromosome for genome-wide summaries

Demonstrates groupby-like logic using dictionaries and defaultdict.
"""

from collections import defaultdict
from typing import Any


def group_by_key(
    records: list[dict], key: str
) -> dict[str, list[dict]]:
    """Group a list of records by a dictionary key.

    Args:
        records: List of dictionaries.
        key: Field name to group by.

    Returns:
        Dictionary mapping key values to lists of matching records.
    """
    groups: dict[str, list[dict]] = defaultdict(list)
    for record in records:
        groups[record[key]].append(record)
    return dict(groups)


def group_variants_by_gene(
    variants: list[dict],
) -> dict[str, list[dict]]:
    """Group variant records by gene name.

    Args:
        variants: List of variant dicts with a 'gene' key.

    Returns:
        Gene -> list of variants mapping.
    """
    return group_by_key(variants, "gene")


def group_by_chromosome(
    features: list[dict],
) -> dict[str, list[dict]]:
    """Group genomic features by chromosome.

    Args:
        features: List of feature dicts with a 'chrom' key.

    Returns:
        Chromosome -> list of features mapping.
    """
    return group_by_key(features, "chrom")


def group_expression_by_sample(
    expression_data: list[dict],
) -> dict[str, dict[str, float]]:
    """Group expression values by sample, creating a gene->value map per sample.

    Args:
        expression_data: List of dicts with 'sample', 'gene', 'value' keys.

    Returns:
        Sample -> {gene: expression_value} mapping.
    """
    samples: dict[str, dict[str, float]] = defaultdict(dict)
    for record in expression_data:
        samples[record["sample"]][record["gene"]] = record["value"]
    return dict(samples)


def aggregate_groups(
    groups: dict[str, list[dict]],
    value_field: str,
    agg_func: str = "mean",
) -> dict[str, float]:
    """Aggregate a numeric field within each group.

    Args:
        groups: Grouped records (output of group_by_key).
        value_field: Numeric field to aggregate.
        agg_func: One of 'mean', 'sum', 'min', 'max', 'count'.

    Returns:
        Group key -> aggregated value.
    """
    result: dict[str, float] = {}
    for key, records in groups.items():
        values = [r[value_field] for r in records if value_field in r]
        if not values:
            result[key] = 0.0
            continue
        if agg_func == "mean":
            result[key] = sum(values) / len(values)
        elif agg_func == "sum":
            result[key] = sum(values)
        elif agg_func == "min":
            result[key] = min(values)
        elif agg_func == "max":
            result[key] = max(values)
        elif agg_func == "count":
            result[key] = float(len(values))
    return result


def mutation_burden_per_gene(
    variants: list[dict],
) -> list[tuple[str, int]]:
    """Count the number of mutations per gene, sorted by burden.

    Args:
        variants: List of variant dicts with 'gene' key.

    Returns:
        List of (gene, count) sorted by count descending.
    """
    gene_groups = group_variants_by_gene(variants)
    burden = [(gene, len(vars_)) for gene, vars_ in gene_groups.items()]
    burden.sort(key=lambda x: x[1], reverse=True)
    return burden


def summary_per_chromosome(
    features: list[dict],
) -> dict[str, dict[str, Any]]:
    """Generate a summary per chromosome: count, total span, gene list.

    Args:
        features: List of dicts with 'chrom', 'gene', 'start', 'end' keys.

    Returns:
        Chromosome -> summary dict.
    """
    chrom_groups = group_by_chromosome(features)
    summary = {}
    for chrom, feats in sorted(chrom_groups.items()):
        genes = [f["gene"] for f in feats]
        starts = [f["start"] for f in feats]
        ends = [f["end"] for f in feats]
        summary[chrom] = {
            "count": len(feats),
            "genes": genes,
            "span": f"{min(starts):,}-{max(ends):,}",
        }
    return summary


if __name__ == "__main__":
    # --- Group variants by gene ---
    print("=== Group Variants by Gene ===")
    variants = [
        {"chrom": "chr17", "pos": 7675088, "gene": "TP53", "ref": "G", "alt": "A", "impact": "missense"},
        {"chrom": "chr17", "pos": 7674230, "gene": "TP53", "ref": "C", "alt": "T", "impact": "nonsense"},
        {"chrom": "chr7", "pos": 55249071, "gene": "EGFR", "ref": "C", "alt": "T", "impact": "missense"},
        {"chrom": "chr17", "pos": 43091434, "gene": "BRCA1", "ref": "A", "alt": "G", "impact": "missense"},
        {"chrom": "chr17", "pos": 43094464, "gene": "BRCA1", "ref": "G", "alt": "T", "impact": "frameshift"},
        {"chrom": "chr7", "pos": 55259515, "gene": "EGFR", "ref": "T", "alt": "G", "impact": "missense"},
        {"chrom": "chr17", "pos": 7676154, "gene": "TP53", "ref": "T", "alt": "C", "impact": "silent"},
        {"chrom": "chr12", "pos": 25398284, "gene": "KRAS", "ref": "C", "alt": "A", "impact": "missense"},
    ]

    gene_groups = group_variants_by_gene(variants)
    for gene, vars_ in sorted(gene_groups.items()):
        print(f"  {gene}: {len(vars_)} variant(s)")
        for v in vars_:
            print(f"    {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} ({v['impact']})")

    # --- Mutation burden ---
    print("\n=== Mutation Burden per Gene ===")
    burden = mutation_burden_per_gene(variants)
    for gene, count in burden:
        bar = "*" * count
        print(f"  {gene:>8}: {count} {bar}")

    # --- Group by chromosome ---
    print("\n=== Summary per Chromosome ===")
    features = [
        {"chrom": "chr7", "gene": "EGFR", "start": 55019017, "end": 55211628},
        {"chrom": "chr7", "gene": "BRAF", "start": 140719327, "end": 140924929},
        {"chrom": "chr17", "gene": "TP53", "start": 7668402, "end": 7687550},
        {"chrom": "chr17", "gene": "BRCA1", "start": 43044295, "end": 43170245},
        {"chrom": "chr12", "gene": "KRAS", "start": 25204789, "end": 25250936},
    ]

    summary = summary_per_chromosome(features)
    for chrom, info in summary.items():
        print(f"  {chrom}: {info['count']} gene(s) [{', '.join(info['genes'])}] span {info['span']}")

    # --- Group expression by sample ---
    print("\n=== Expression by Sample ===")
    expr_data = [
        {"sample": "tumor_1", "gene": "TP53", "value": 120.5},
        {"sample": "tumor_1", "gene": "EGFR", "value": 350.2},
        {"sample": "tumor_1", "gene": "MYC", "value": 500.0},
        {"sample": "normal_1", "gene": "TP53", "value": 45.3},
        {"sample": "normal_1", "gene": "EGFR", "value": 80.1},
        {"sample": "normal_1", "gene": "MYC", "value": 60.0},
    ]

    by_sample = group_expression_by_sample(expr_data)
    for sample, genes in sorted(by_sample.items()):
        gene_str = ", ".join(f"{g}={v:.1f}" for g, v in genes.items())
        print(f"  {sample}: {gene_str}")

    # --- Aggregate per group ---
    print("\n=== Average Expression per Gene (across samples) ===")
    gene_expr_groups = group_by_key(expr_data, "gene")
    avg_expr = aggregate_groups(gene_expr_groups, "value", "mean")
    for gene, avg in sorted(avg_expr.items(), key=lambda x: x[1], reverse=True):
        print(f"  {gene:>8}: mean={avg:.1f}")
