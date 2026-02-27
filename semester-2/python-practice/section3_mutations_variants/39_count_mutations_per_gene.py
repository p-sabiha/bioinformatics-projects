"""
Problem 39: Count Mutations Per Gene from a List of Mutations

Biological Context:
    In genomic studies, variants are often annotated with the gene they fall in.
    Understanding how many mutations each gene carries helps identify genes under
    mutational burden — a key step in cancer genomics and rare disease analysis.
    Genes with unusually high mutation counts may be driver genes or may reside
    in mutational hotspots.

Task:
    Given a list of mutation records (each with a gene name), count the total
    number of mutations per gene and rank them.
"""


def count_mutations_per_gene(mutations: list[dict]) -> dict[str, int]:
    """
    Count mutations per gene.

    Args:
        mutations: List of dicts, each with at least a 'gene' key.

    Returns:
        Dict mapping gene name to mutation count.
    """
    counts: dict[str, int] = {}
    for mut in mutations:
        gene = mut.get("gene", "Unknown")
        counts[gene] = counts.get(gene, 0) + 1
    return counts


def rank_genes_by_mutations(counts: dict[str, int]) -> list[tuple[str, int]]:
    """
    Rank genes by mutation count (descending).

    Args:
        counts: Dict mapping gene name to mutation count.

    Returns:
        Sorted list of (gene, count) tuples, highest count first.
    """
    return sorted(counts.items(), key=lambda x: x[1], reverse=True)


if __name__ == "__main__":
    # --- Sample mutation data ---
    # Simulates annotated variants from a VCF or MAF file
    mutations = [
        {"gene": "TP53",  "chr": "chr17", "pos": 7578406, "ref": "C", "alt": "T"},
        {"gene": "TP53",  "chr": "chr17", "pos": 7578457, "ref": "G", "alt": "A"},
        {"gene": "TP53",  "chr": "chr17", "pos": 7578502, "ref": "A", "alt": "G"},
        {"gene": "BRCA1", "chr": "chr17", "pos": 43044295, "ref": "T", "alt": "C"},
        {"gene": "BRCA1", "chr": "chr17", "pos": 43045710, "ref": "G", "alt": "T"},
        {"gene": "EGFR",  "chr": "chr7",  "pos": 55242465, "ref": "C", "alt": "T"},
        {"gene": "EGFR",  "chr": "chr7",  "pos": 55242467, "ref": "G", "alt": "A"},
        {"gene": "EGFR",  "chr": "chr7",  "pos": 55242480, "ref": "T", "alt": "G"},
        {"gene": "EGFR",  "chr": "chr7",  "pos": 55242490, "ref": "A", "alt": "C"},
        {"gene": "KRAS",  "chr": "chr12", "pos": 25398284, "ref": "G", "alt": "T"},
        {"gene": "BRAF",  "chr": "chr7",  "pos": 140753336, "ref": "A", "alt": "T"},
        {"gene": "BRAF",  "chr": "chr7",  "pos": 140753337, "ref": "C", "alt": "A"},
        {"gene": "PIK3CA","chr": "chr3",  "pos": 178936091, "ref": "G", "alt": "A"},
        {"gene": "TP53",  "chr": "chr17", "pos": 7578550, "ref": "T", "alt": "C"},
    ]

    print(f"Total mutations in dataset: {len(mutations)}\n")

    # Count mutations per gene
    counts = count_mutations_per_gene(mutations)

    # Rank and display
    ranked = rank_genes_by_mutations(counts)
    print("Mutations per gene (ranked):")
    print("-" * 30)
    for rank, (gene, count) in enumerate(ranked, 1):
        bar = "#" * count
        print(f"  {rank}. {gene:8s}  {count:3d}  {bar}")

    print(f"\nTotal genes with mutations: {len(counts)}")
    print(f"Most mutated gene: {ranked[0][0]} ({ranked[0][1]} mutations)")
