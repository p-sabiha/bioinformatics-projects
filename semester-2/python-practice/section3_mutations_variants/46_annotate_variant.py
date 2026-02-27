"""
Problem 46: Annotate Variant Position with Gene (Given Gene Coordinates)

Biological Context:
    Variant annotation is the process of determining which gene (if any) a
    variant falls within, and what functional impact it might have. This is
    a critical step in clinical genomics.

    Given a list of gene coordinates (chromosome, start, end, gene name) and
    a list of variant positions, we can determine which variants overlap with
    known genes. Variants that fall within gene regions are more likely to
    have functional consequences than intergenic variants.

Task:
    Given gene coordinates and variant positions, annotate each variant with
    the gene it overlaps (or 'intergenic' if it doesn't fall in any gene).
"""


def build_gene_index(genes: list[dict]) -> dict[str, list[dict]]:
    """
    Build an index of genes organized by chromosome for fast lookup.

    Args:
        genes: List of dicts with keys 'chr', 'start', 'end', 'gene'.

    Returns:
        Dict mapping chromosome to a list of gene records on that chromosome.
    """
    index: dict[str, list[dict]] = {}
    for gene in genes:
        chrom = gene["chr"]
        if chrom not in index:
            index[chrom] = []
        index[chrom].append(gene)
    # Sort by start position for efficient searching
    for chrom in index:
        index[chrom].sort(key=lambda g: g["start"])
    return index


def annotate_variant(
    chrom: str, pos: int, gene_index: dict[str, list[dict]]
) -> list[str]:
    """
    Find which gene(s) a variant position overlaps.

    Args:
        chrom: Chromosome name.
        pos: 1-based variant position.
        gene_index: Gene index built by build_gene_index().

    Returns:
        List of gene names the variant falls within. Empty list if intergenic.
    """
    overlapping_genes = []
    genes_on_chrom = gene_index.get(chrom, [])
    for gene in genes_on_chrom:
        if gene["start"] <= pos <= gene["end"]:
            overlapping_genes.append(gene["gene"])
    return overlapping_genes


def annotate_variants(
    variants: list[dict], genes: list[dict]
) -> list[dict]:
    """
    Annotate a list of variants with overlapping gene information.

    Args:
        variants: List of dicts with at least 'chr' and 'pos' keys.
        genes: List of gene coordinate dicts.

    Returns:
        List of variant dicts with an added 'annotation' key.
    """
    gene_index = build_gene_index(genes)
    annotated = []
    for var in variants:
        overlapping = annotate_variant(var["chr"], var["pos"], gene_index)
        var_copy = dict(var)
        if overlapping:
            var_copy["annotation"] = ", ".join(overlapping)
            var_copy["region"] = "genic"
        else:
            var_copy["annotation"] = "intergenic"
            var_copy["region"] = "intergenic"
        annotated.append(var_copy)
    return annotated


if __name__ == "__main__":
    # --- Sample gene coordinates ---
    # Simplified gene positions (not real coordinates, for demonstration)
    genes = [
        {"chr": "chr1", "start": 10000, "end": 15000, "gene": "GENE_A"},
        {"chr": "chr1", "start": 20000, "end": 30000, "gene": "GENE_B"},
        {"chr": "chr1", "start": 28000, "end": 35000, "gene": "GENE_C"},  # overlaps B
        {"chr": "chr2", "start": 5000,  "end": 12000, "gene": "GENE_D"},
        {"chr": "chr2", "start": 50000, "end": 60000, "gene": "GENE_E"},
        {"chr": "chr3", "start": 1000,  "end": 8000,  "gene": "GENE_F"},
    ]

    # --- Sample variants to annotate ---
    variants = [
        {"chr": "chr1", "pos": 12500, "ref": "A", "alt": "G"},  # inside GENE_A
        {"chr": "chr1", "pos": 17000, "ref": "C", "alt": "T"},  # intergenic
        {"chr": "chr1", "pos": 25000, "ref": "G", "alt": "A"},  # inside GENE_B
        {"chr": "chr1", "pos": 29000, "ref": "T", "alt": "C"},  # overlaps B and C
        {"chr": "chr2", "pos": 8000,  "ref": "A", "alt": "T"},  # inside GENE_D
        {"chr": "chr2", "pos": 40000, "ref": "C", "alt": "G"},  # intergenic
        {"chr": "chr3", "pos": 5000,  "ref": "G", "alt": "T"},  # inside GENE_F
        {"chr": "chr4", "pos": 1000,  "ref": "T", "alt": "A"},  # no genes on chr4
    ]

    print("Gene coordinates:")
    print("-" * 55)
    for g in genes:
        span = g["end"] - g["start"]
        print(f"  {g['chr']:6s}  {g['start']:>7d}-{g['end']:>7d}  "
              f"{g['gene']:10s}  ({span:,} bp)")

    print(f"\nAnnotating {len(variants)} variants...\n")

    annotated = annotate_variants(variants, genes)

    print("Variant Annotations:")
    print("-" * 65)
    for v in annotated:
        symbol = "*" if v["region"] == "genic" else " "
        print(
            f" {symbol} {v['chr']:6s}:{v['pos']:<8d}  "
            f"{v['ref']}>{v['alt']}  => {v['annotation']}"
        )

    # Summary
    genic = sum(1 for v in annotated if v["region"] == "genic")
    intergenic = sum(1 for v in annotated if v["region"] == "intergenic")
    print(f"\n--- Summary ---")
    print(f"  Genic variants:      {genic}")
    print(f"  Intergenic variants: {intergenic}")
