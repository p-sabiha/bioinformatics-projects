"""
Problem 64: Map Variant Positions to Genes

Biological Context:
    After identifying genetic variants (SNPs, indels) through variant calling
    pipelines (GATK, bcftools), the next step is to determine which genes
    they affect. This process, called variant annotation, is fundamental to:
      - Identifying potential disease-causing mutations
      - Prioritizing variants in clinical genomics
      - Interpreting GWAS (genome-wide association study) results

    A variant at position chr7:55,249,071 might fall within the EGFR gene,
    which is relevant for cancer treatment. Tools like VEP (Variant Effect
    Predictor) and ANNOVAR perform this annotation at scale.

Task:
    Given a set of gene coordinates and a list of variant positions,
    determine which gene (if any) each variant falls within. Report
    intergenic variants as well.
"""


def parse_gene_coords(gff_text: str) -> list[dict]:
    """Parse gene coordinates from GFF-formatted text."""
    genes: list[dict] = []
    for line in gff_text.strip().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 9 or fields[2] != "gene":
            continue
        attrs: dict[str, str] = {}
        for item in fields[8].strip().rstrip(";").split(";"):
            item = item.strip()
            if "=" in item:
                k, _, v = item.partition("=")
                attrs[k.strip()] = v.strip()
        genes.append({
            "name": attrs.get("Name", attrs.get("ID", "unknown")),
            "chrom": fields[0],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": fields[6],
        })
    return genes


def build_chrom_gene_index(genes: list[dict]) -> dict[str, list[dict]]:
    """Group genes by chromosome, sorted by start position."""
    index: dict[str, list[dict]] = {}
    for g in genes:
        index.setdefault(g["chrom"], []).append(g)
    for chrom in index:
        index[chrom].sort(key=lambda x: x["start"])
    return index


def map_variant_to_genes(
    chrom: str,
    position: int,
    chrom_index: dict[str, list[dict]],
) -> list[str]:
    """
    Find all genes that overlap a single variant position.

    A variant at position P overlaps gene [start, end] if start <= P <= end.

    Args:
        chrom: Chromosome name.
        position: 1-based genomic position.
        chrom_index: Chromosome-indexed gene dict.

    Returns:
        List of gene names overlapping this position (empty if intergenic).
    """
    if chrom not in chrom_index:
        return []

    overlapping = []
    for gene in chrom_index[chrom]:
        if gene["start"] <= position <= gene["end"]:
            overlapping.append(gene["name"])

    return overlapping


def find_nearest_gene(
    chrom: str,
    position: int,
    chrom_index: dict[str, list[dict]],
) -> tuple[str, int] | None:
    """
    For intergenic variants, find the nearest gene and distance.

    Returns:
        Tuple of (gene_name, distance) or None if chromosome not found.
    """
    if chrom not in chrom_index:
        return None

    min_dist = float("inf")
    nearest = None

    for gene in chrom_index[chrom]:
        if gene["start"] <= position <= gene["end"]:
            return (gene["name"], 0)  # inside a gene

        # Distance to nearest edge of the gene
        dist = min(abs(position - gene["start"]), abs(position - gene["end"]))
        if dist < min_dist:
            min_dist = dist
            nearest = gene["name"]

    if nearest is not None:
        return (nearest, int(min_dist))
    return None


def annotate_variants(
    variants: list[dict],
    chrom_index: dict[str, list[dict]],
) -> list[dict]:
    """
    Annotate a list of variants with gene information.

    Args:
        variants: List of dicts with 'chrom', 'position', 'ref', 'alt' keys.
        chrom_index: Chromosome-indexed gene dict.

    Returns:
        List of annotated variant dicts with additional 'genes' and
        'nearest_gene' fields.
    """
    annotated = []
    for var in variants:
        chrom = var["chrom"]
        pos = var["position"]

        genes_hit = map_variant_to_genes(chrom, pos, chrom_index)
        nearest = find_nearest_gene(chrom, pos, chrom_index)

        result = {
            **var,
            "genes": genes_hit,
            "location": "genic" if genes_hit else "intergenic",
        }

        if nearest:
            result["nearest_gene"] = nearest[0]
            result["distance_to_nearest"] = nearest[1]

        annotated.append(result)

    return annotated


if __name__ == "__main__":
    # --- Gene annotation data (GFF format) ---
    gene_gff = """\
##gff-version 3
chr7\tensembl\tgene\t55019021\t55211628\t.\t+\t.\tID=ENSG00000146648;Name=EGFR
chr7\tensembl\tgene\t140753336\t140924764\t.\t-\t.\tID=ENSG00000157764;Name=BRAF
chr17\tensembl\tgene\t43044295\t43170245\t.\t-\t.\tID=ENSG00000012048;Name=BRCA1
chr17\tensembl\tgene\t7661779\t7687550\t.\t+\t.\tID=ENSG00000141510;Name=TP53
chr12\tensembl\tgene\t25205246\t25250929\t.\t-\t.\tID=ENSG00000133703;Name=KRAS
chr1\tensembl\tgene\t11869\t14409\t.\t+\t.\tID=ENSG00000223972;Name=DDX11L1
chr1\tensembl\tgene\t69091\t70008\t.\t+\t.\tID=ENSG00000186092;Name=OR4F5
"""

    # --- Variant data (simulated VCF-like records) ---
    variants = [
        {"chrom": "chr7", "position": 55249071, "ref": "T", "alt": "G",
         "note": "EGFR T790M (drug resistance in lung cancer)"},
        {"chrom": "chr7", "position": 140753336, "ref": "A", "alt": "T",
         "note": "BRAF start position"},
        {"chrom": "chr7", "position": 140801418, "ref": "T", "alt": "A",
         "note": "BRAF V600E (melanoma driver)"},
        {"chrom": "chr17", "position": 43091434, "ref": "A", "alt": "G",
         "note": "BRCA1 variant (breast cancer risk)"},
        {"chrom": "chr17", "position": 7674220, "ref": "C", "alt": "T",
         "note": "TP53 R175H (most common TP53 hotspot)"},
        {"chrom": "chr12", "position": 25245350, "ref": "C", "alt": "A",
         "note": "KRAS G12V (pancreatic cancer driver)"},
        {"chrom": "chr1", "position": 50000, "ref": "A", "alt": "T",
         "note": "Intergenic variant between DDX11L1 and OR4F5"},
        {"chrom": "chr7", "position": 100000000, "ref": "G", "alt": "C",
         "note": "Intergenic on chr7"},
        {"chrom": "chrX", "position": 12345, "ref": "A", "alt": "G",
         "note": "Chromosome not in annotation"},
    ]

    print("=" * 60)
    print("Variant-to-Gene Mapping Demo")
    print("=" * 60)

    # Build gene index
    genes = parse_gene_coords(gene_gff)
    chrom_index = build_chrom_gene_index(genes)

    print(f"\nGene database: {len(genes)} genes across {len(chrom_index)} chromosomes")

    # Annotate variants
    annotated = annotate_variants(variants, chrom_index)

    print(f"Variants to annotate: {len(variants)}\n")

    genic_count = 0
    intergenic_count = 0

    for var in annotated:
        print(f"  {var['chrom']}:{var['position']:>12,} {var['ref']}>{var['alt']}")
        print(f"    Note: {var['note']}")

        if var["genes"]:
            genic_count += 1
            print(f"    Location: GENIC - in {', '.join(var['genes'])}")
        else:
            intergenic_count += 1
            if "nearest_gene" in var:
                print(
                    f"    Location: INTERGENIC - nearest gene: {var['nearest_gene']} "
                    f"({var['distance_to_nearest']:,} bp away)"
                )
            else:
                print(f"    Location: INTERGENIC - no genes on this chromosome in database")
        print()

    # Summary
    print("=" * 60)
    print("Summary")
    print("=" * 60)
    print(f"  Total variants : {len(annotated)}")
    print(f"  Genic          : {genic_count}")
    print(f"  Intergenic     : {intergenic_count}")
