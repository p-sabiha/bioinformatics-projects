"""
Problem 109: Annotate Variants with Exon/Intron/UTR Region

Given a gene model (exons, introns, UTRs) and variant positions,
determine which genomic region each variant falls in:
  - 5' UTR
  - Exon (coding)
  - Intron
  - 3' UTR
  - Upstream / Downstream / Intergenic
"""

from typing import Optional


def build_gene_model(
    chrom: str,
    strand: str,
    tx_start: int,
    tx_end: int,
    cds_start: int,
    cds_end: int,
    exon_starts: list[int],
    exon_ends: list[int],
    gene_name: str = "GENE",
) -> dict:
    """Build a structured gene model from transcript coordinates.

    Args:
        chrom: Chromosome.
        strand: '+' or '-'.
        tx_start: Transcription start (0-based).
        tx_end: Transcription end.
        cds_start: Coding sequence start.
        cds_end: Coding sequence end.
        exon_starts: List of exon start positions.
        exon_ends: List of exon end positions.
        gene_name: Gene symbol.

    Returns:
        Gene model dict with all regions annotated.
    """
    regions = []

    for i in range(len(exon_starts)):
        ex_start = exon_starts[i]
        ex_end = exon_ends[i]

        # Determine what parts of this exon are UTR vs CDS
        if ex_end <= cds_start:
            # Entire exon is in 5' UTR (or 3' UTR on minus strand)
            utr_type = "5_UTR" if strand == "+" else "3_UTR"
            regions.append({"type": utr_type, "start": ex_start, "end": ex_end, "exon_num": i + 1})
        elif ex_start >= cds_end:
            # Entire exon is in 3' UTR (or 5' UTR on minus strand)
            utr_type = "3_UTR" if strand == "+" else "5_UTR"
            regions.append({"type": utr_type, "start": ex_start, "end": ex_end, "exon_num": i + 1})
        else:
            # Exon overlaps CDS boundary
            if ex_start < cds_start:
                utr_type = "5_UTR" if strand == "+" else "3_UTR"
                regions.append({"type": utr_type, "start": ex_start, "end": cds_start, "exon_num": i + 1})
            coding_start = max(ex_start, cds_start)
            coding_end = min(ex_end, cds_end)
            regions.append({"type": "exon", "start": coding_start, "end": coding_end, "exon_num": i + 1})
            if ex_end > cds_end:
                utr_type = "3_UTR" if strand == "+" else "5_UTR"
                regions.append({"type": utr_type, "start": cds_end, "end": ex_end, "exon_num": i + 1})

        # Add intron between this exon and the next
        if i < len(exon_starts) - 1:
            intron_start = ex_end
            intron_end = exon_starts[i + 1]
            regions.append({"type": "intron", "start": intron_start, "end": intron_end, "intron_num": i + 1})

    return {
        "gene": gene_name,
        "chrom": chrom,
        "strand": strand,
        "tx_start": tx_start,
        "tx_end": tx_end,
        "cds_start": cds_start,
        "cds_end": cds_end,
        "regions": regions,
    }


def annotate_variant(
    position: int,
    gene_model: dict,
    upstream_window: int = 2000,
    downstream_window: int = 500,
) -> dict:
    """Annotate a single variant position with its genomic region.

    Args:
        position: Variant position (0-based).
        gene_model: Gene model dict from build_gene_model.
        upstream_window: Bases upstream to consider as "upstream".
        downstream_window: Bases downstream to consider as "downstream".

    Returns:
        Annotation dict with region, distance info.
    """
    tx_start = gene_model["tx_start"]
    tx_end = gene_model["tx_end"]
    strand = gene_model["strand"]

    # Check if upstream or downstream
    if strand == "+":
        if position < tx_start - upstream_window:
            return {"region": "intergenic", "distance_to_gene": tx_start - position}
        elif position < tx_start:
            return {"region": "upstream", "distance": tx_start - position}
        elif position >= tx_end + downstream_window:
            return {"region": "intergenic", "distance_to_gene": position - tx_end}
        elif position >= tx_end:
            return {"region": "downstream", "distance": position - tx_end}
    else:  # minus strand: upstream is after tx_end
        if position >= tx_end + upstream_window:
            return {"region": "intergenic", "distance_to_gene": position - tx_end}
        elif position >= tx_end:
            return {"region": "upstream", "distance": position - tx_end}
        elif position < tx_start - downstream_window:
            return {"region": "intergenic", "distance_to_gene": tx_start - position}
        elif position < tx_start:
            return {"region": "downstream", "distance": tx_start - position}

    # Within the gene -- check which region
    for region in gene_model["regions"]:
        if region["start"] <= position < region["end"]:
            result = {"region": region["type"]}
            if region["type"] == "exon":
                result["exon_num"] = region["exon_num"]
            elif region["type"] == "intron":
                result["intron_num"] = region["intron_num"]
                # Distance to nearest splice site
                dist_to_donor = position - region["start"]
                dist_to_acceptor = region["end"] - position
                result["dist_to_nearest_splice"] = min(dist_to_donor, dist_to_acceptor)
                if dist_to_donor <= 2 or dist_to_acceptor <= 2:
                    result["splice_region"] = True
            elif "UTR" in region["type"]:
                result["exon_num"] = region.get("exon_num")
            return result

    return {"region": "unknown"}


def annotate_variants_batch(
    variants: list[dict],
    gene_model: dict,
) -> list[dict]:
    """Annotate a list of variants.

    Args:
        variants: List of variant dicts with 'pos' key.
        gene_model: Gene model dict.

    Returns:
        List of variants with added annotation fields.
    """
    annotated = []
    for var in variants:
        annotation = annotate_variant(var["pos"], gene_model)
        result = dict(var)
        result["annotation"] = annotation
        annotated.append(result)
    return annotated


if __name__ == "__main__":
    # Build a sample gene model
    # Gene structure:
    #   [5'UTR-exon1---][intron1][--exon2-CDS--][intron2][--exon3-CDS-3'UTR]
    gene = build_gene_model(
        chrom="chr17",
        strand="+",
        tx_start=100,
        tx_end=700,
        cds_start=150,   # CDS starts within exon 1
        cds_end=650,      # CDS ends within exon 3
        exon_starts=[100, 250, 500],
        exon_ends=[200, 400, 700],
        gene_name="EXAMPLE_GENE",
    )

    print("=== Gene Model ===")
    print(f"Gene: {gene['gene']} ({gene['chrom']}:{gene['tx_start']}-{gene['tx_end']}, {gene['strand']})")
    print(f"CDS: {gene['cds_start']}-{gene['cds_end']}")
    print(f"\nRegions:")
    for r in gene["regions"]:
        extra = ""
        if "exon_num" in r:
            extra = f" (exon {r['exon_num']})"
        elif "intron_num" in r:
            extra = f" (intron {r['intron_num']})"
        print(f"  {r['start']:>5}-{r['end']:<5} {r['type']}{extra}")

    # Annotate test variants
    print("\n=== Variant Annotation ===")
    test_variants = [
        {"id": "var1", "pos": 50, "ref": "A", "alt": "G"},     # upstream
        {"id": "var2", "pos": 120, "ref": "C", "alt": "T"},    # 5' UTR
        {"id": "var3", "pos": 170, "ref": "G", "alt": "A"},    # exon 1 (CDS)
        {"id": "var4", "pos": 220, "ref": "T", "alt": "C"},    # intron 1
        {"id": "var5", "pos": 201, "ref": "A", "alt": "G"},    # intron 1, near splice
        {"id": "var6", "pos": 300, "ref": "C", "alt": "A"},    # exon 2 (CDS)
        {"id": "var7", "pos": 450, "ref": "G", "alt": "T"},    # intron 2
        {"id": "var8", "pos": 550, "ref": "A", "alt": "C"},    # exon 3 (CDS)
        {"id": "var9", "pos": 660, "ref": "T", "alt": "A"},    # 3' UTR
        {"id": "var10", "pos": 750, "ref": "C", "alt": "G"},   # downstream
        {"id": "var11", "pos": 5000, "ref": "A", "alt": "T"},  # intergenic
    ]

    annotated = annotate_variants_batch(test_variants, gene)
    for v in annotated:
        ann = v["annotation"]
        region = ann["region"]
        details = ""
        if "exon_num" in ann:
            details = f" (exon {ann['exon_num']})"
        elif "intron_num" in ann:
            details = f" (intron {ann['intron_num']}"
            if ann.get("splice_region"):
                details += ", SPLICE REGION"
            if "dist_to_nearest_splice" in ann:
                details += f", {ann['dist_to_nearest_splice']}bp from splice site"
            details += ")"
        elif "distance" in ann:
            details = f" ({ann['distance']}bp away)"
        elif "distance_to_gene" in ann:
            details = f" ({ann['distance_to_gene']}bp from gene)"

        print(f"  {v['id']:>6}: pos={v['pos']:>5}  {v['ref']}>{v['alt']}  -> {region}{details}")
