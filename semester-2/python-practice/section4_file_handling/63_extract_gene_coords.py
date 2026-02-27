"""
Problem 63: Extract Gene Coordinates from GFF Data

Biological Context:
    Extracting gene coordinates from annotation files is a core task in
    genomics. You need gene coordinates to:
      - Determine if a variant falls within a gene
      - Extract promoter regions (e.g., 2 kb upstream of gene start)
      - Calculate gene density across chromosomes
      - Create BED files for tools like bedtools or IGV visualization

    This script parses GFF data, extracts gene-level features, and
    organizes them into a clean lookup structure indexed by gene name
    and chromosome.

Task:
    Parse GFF data, extract genes, and build a gene coordinate database.
    Support lookups by gene name and by genomic region.
"""


def parse_gff_genes(gff_text: str) -> list[dict]:
    """
    Parse GFF text and return only gene-level features.

    Returns:
        List of gene dicts with keys: name, gene_id, chrom, start, end,
        strand, biotype.
    """
    genes: list[dict] = []

    for line in gff_text.strip().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        fields = line.split("\t")
        if len(fields) < 9:
            continue

        if fields[2] != "gene":
            continue

        # Parse attributes
        attrs: dict[str, str] = {}
        for item in fields[8].strip().rstrip(";").split(";"):
            item = item.strip()
            if "=" in item:
                k, _, v = item.partition("=")
                attrs[k.strip()] = v.strip()

        gene = {
            "name": attrs.get("Name", "unknown"),
            "gene_id": attrs.get("ID", "unknown"),
            "chrom": fields[0],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": fields[6],
            "biotype": attrs.get("biotype", "unknown"),
            "source": fields[1],
        }
        genes.append(gene)

    return genes


def build_gene_index(genes: list[dict]) -> dict[str, dict]:
    """
    Build a dictionary indexed by gene name for quick lookups.

    Args:
        genes: List of gene dicts from parse_gff_genes().

    Returns:
        Dict mapping gene_name -> gene_dict.
    """
    return {g["name"]: g for g in genes}


def build_chrom_index(genes: list[dict]) -> dict[str, list[dict]]:
    """
    Group genes by chromosome.

    Returns:
        Dict mapping chrom -> sorted list of gene dicts.
    """
    chrom_genes: dict[str, list[dict]] = {}
    for g in genes:
        chrom_genes.setdefault(g["chrom"], []).append(g)

    # Sort each chromosome's genes by start position
    for chrom in chrom_genes:
        chrom_genes[chrom].sort(key=lambda x: x["start"])

    return chrom_genes


def get_promoter_region(
    gene: dict, upstream: int = 2000, downstream: int = 200
) -> tuple[str, int, int]:
    """
    Calculate the promoter region for a gene.

    Promoter is defined as upstream_bp before TSS to downstream_bp after TSS.
    TSS (Transcription Start Site) depends on strand:
      - '+' strand: TSS = gene start
      - '-' strand: TSS = gene end

    Returns:
        Tuple of (chrom, promoter_start, promoter_end).
    """
    if gene["strand"] == "+":
        tss = gene["start"]
        prom_start = max(1, tss - upstream)
        prom_end = tss + downstream
    else:
        tss = gene["end"]
        prom_start = max(1, tss - downstream)
        prom_end = tss + upstream

    return (gene["chrom"], prom_start, prom_end)


def genes_in_region(
    chrom_index: dict[str, list[dict]],
    chrom: str,
    start: int,
    end: int,
) -> list[dict]:
    """
    Find all genes overlapping a given genomic region.

    Two intervals [a, b] and [c, d] overlap if a <= d and c <= b.
    """
    if chrom not in chrom_index:
        return []

    overlapping = []
    for gene in chrom_index[chrom]:
        if gene["start"] <= end and start <= gene["end"]:
            overlapping.append(gene)

    return overlapping


if __name__ == "__main__":
    # --- Sample GFF data with multiple genes ---
    sample_gff = """\
##gff-version 3
chr1\tensembl\tgene\t11869\t14409\t.\t+\t.\tID=ENSG00000223972;Name=DDX11L1;biotype=transcribed_unprocessed_pseudogene
chr1\thavana\tgene\t14404\t29570\t.\t-\t.\tID=ENSG00000227232;Name=WASH7P;biotype=unprocessed_pseudogene
chr1\tensembl\tgene\t69091\t70008\t.\t+\t.\tID=ENSG00000186092;Name=OR4F5;biotype=protein_coding
chr1\tensembl\texon\t69091\t70008\t.\t+\t.\tID=exon_OR4F5;Parent=ENSG00000186092
chr7\tensembl\tgene\t55019021\t55211628\t.\t+\t.\tID=ENSG00000146648;Name=EGFR;biotype=protein_coding
chr7\tensembl\tgene\t140753336\t140924764\t.\t-\t.\tID=ENSG00000157764;Name=BRAF;biotype=protein_coding
chr17\tensembl\tgene\t43044295\t43170245\t.\t-\t.\tID=ENSG00000012048;Name=BRCA1;biotype=protein_coding
chr17\tensembl\tgene\t7661779\t7687550\t.\t+\t.\tID=ENSG00000141510;Name=TP53;biotype=protein_coding
chr12\tensembl\tgene\t25205246\t25250929\t.\t-\t.\tID=ENSG00000133703;Name=KRAS;biotype=protein_coding
"""

    print("=" * 60)
    print("Gene Coordinate Extraction Demo")
    print("=" * 60)

    # Parse and extract genes
    genes = parse_gff_genes(sample_gff)
    print(f"\nExtracted {len(genes)} genes:\n")

    for g in genes:
        length = g["end"] - g["start"] + 1
        print(
            f"  {g['name']:10s} {g['chrom']:5s}:{g['start']:>12,}-{g['end']:>12,} "
            f"({g['strand']}) {length:>10,} bp  [{g['biotype']}]"
        )

    # Build indexes
    name_index = build_gene_index(genes)
    chrom_index = build_chrom_index(genes)

    # Lookup by name
    print("\n--- Lookup by Gene Name ---")
    for query in ["BRCA1", "EGFR", "TP53", "KRAS"]:
        gene = name_index.get(query)
        if gene:
            print(f"  {query}: {gene['chrom']}:{gene['start']:,}-{gene['end']:,} ({gene['strand']})")
        else:
            print(f"  {query}: not found")

    # Genes per chromosome
    print("\n--- Genes per Chromosome ---")
    for chrom, gene_list in sorted(chrom_index.items()):
        names = ", ".join(g["name"] for g in gene_list)
        print(f"  {chrom}: {len(gene_list)} genes ({names})")

    # Promoter regions
    print("\n--- Promoter Regions (2 kb upstream, 200 bp downstream of TSS) ---")
    for g in genes:
        chrom, pstart, pend = get_promoter_region(g, upstream=2000, downstream=200)
        print(f"  {g['name']:10s} TSS promoter: {chrom}:{pstart:>12,}-{pend:>12,}")

    # Region query: find genes overlapping a region on chr1
    print("\n--- Genes Overlapping chr1:10000-70000 ---")
    hits = genes_in_region(chrom_index, "chr1", 10000, 70000)
    for g in hits:
        print(f"  {g['name']:10s} {g['start']:>12,}-{g['end']:>12,}")

    # Region query: find genes overlapping chr17:7000000-44000000
    print("\n--- Genes Overlapping chr17:7,000,000-44,000,000 ---")
    hits2 = genes_in_region(chrom_index, "chr17", 7_000_000, 44_000_000)
    for g in hits2:
        print(f"  {g['name']:10s} {g['start']:>12,}-{g['end']:>12,}")
