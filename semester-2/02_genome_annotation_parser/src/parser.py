#!/usr/bin/env python3
"""
Genome Annotation Parser (GFF3)

This script parses a GFF3 genome annotation file and extracts comprehensive
statistics about genes, exons, CDS features, and their distribution across
chromosomes.

GFF3 Format (9 tab-separated columns):
    1. seqid      - Chromosome / scaffold identifier
    2. source     - Annotation source (e.g., Ensembl)
    3. type       - Feature type (gene, mRNA, exon, CDS, etc.)
    4. start      - Start position (1-based, inclusive)
    5. end        - End position (1-based, inclusive)
    6. score      - Numeric score or '.'
    7. strand     - '+' (forward) or '-' (reverse)
    8. phase      - Reading frame for CDS (0, 1, 2) or '.'
    9. attributes - Semicolon-separated key=value pairs (ID, Name, Parent, etc.)

Usage:
    python src/parser.py

Author: Sabiha | Semester 2 Bioinformatics Portfolio
"""

import csv
import os
import sys
from typing import Any, Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

class GFFFeature:
    """Represents a single feature (line) from a GFF3 file."""

    def __init__(
        self,
        seqid: str,
        source: str,
        feature_type: str,
        start: int,
        end: int,
        score: str,
        strand: str,
        phase: str,
        attributes: Dict[str, str],
    ) -> None:
        self.seqid = seqid
        self.source = source
        self.feature_type = feature_type
        self.start = start
        self.end = end
        self.score = score
        self.strand = strand
        self.phase = phase
        self.attributes = attributes

    @property
    def length(self) -> int:
        """Feature length in base pairs (inclusive coordinates)."""
        return self.end - self.start + 1

    @property
    def feature_id(self) -> str:
        return self.attributes.get("ID", "")

    @property
    def name(self) -> str:
        return self.attributes.get("Name", self.feature_id)

    @property
    def parent(self) -> str:
        return self.attributes.get("Parent", "")

    def __repr__(self) -> str:
        return (
            f"GFFFeature({self.feature_type}, {self.seqid}:"
            f"{self.start}-{self.end}, {self.strand}, ID={self.feature_id})"
        )


class GeneModel:
    """A gene and its child features (mRNAs, exons, CDS)."""

    def __init__(self, gene_feature: GFFFeature) -> None:
        self.gene = gene_feature
        self.mrnas: List[GFFFeature] = []
        self.exons: List[GFFFeature] = []
        self.cds: List[GFFFeature] = []

    @property
    def gene_id(self) -> str:
        return self.gene.feature_id

    @property
    def gene_name(self) -> str:
        return self.gene.name

    @property
    def chromosome(self) -> str:
        return self.gene.seqid

    @property
    def length(self) -> int:
        return self.gene.length

    @property
    def exon_count(self) -> int:
        return len(self.exons)

    @property
    def cds_count(self) -> int:
        return len(self.cds)

    @property
    def total_exon_length(self) -> int:
        return sum(e.length for e in self.exons)

    @property
    def total_cds_length(self) -> int:
        return sum(c.length for c in self.cds)


# ---------------------------------------------------------------------------
# GFF3 Parsing
# ---------------------------------------------------------------------------

def parse_attributes(attr_string: str) -> Dict[str, str]:
    """Parse GFF3 attribute column (key=value pairs separated by semicolons).

    Example: "ID=gene01;Name=BRCA1;biotype=protein_coding"
    Returns: {"ID": "gene01", "Name": "BRCA1", "biotype": "protein_coding"}
    """
    attrs: Dict[str, str] = {}
    if not attr_string or attr_string == ".":
        return attrs

    for pair in attr_string.strip().split(";"):
        pair = pair.strip()
        if "=" in pair:
            key, value = pair.split("=", 1)
            attrs[key.strip()] = value.strip()

    return attrs


def parse_gff3(filepath: str) -> List[GFFFeature]:
    """Parse a GFF3 file and return a list of GFFFeature objects.

    Skips comment lines (#) and blank lines. Validates basic column count.
    """
    features: List[GFFFeature] = []
    line_num = 0

    with open(filepath) as fh:
        for raw_line in fh:
            line_num += 1
            line = raw_line.strip()

            # Skip blank lines, comments, and directives
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            if len(cols) != 9:
                print(f"  WARNING: line {line_num} has {len(cols)} columns (expected 9), skipping.")
                continue

            seqid, source, ftype, start_s, end_s, score, strand, phase, attr_s = cols

            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError:
                print(f"  WARNING: invalid coordinates on line {line_num}, skipping.")
                continue

            attrs = parse_attributes(attr_s)

            features.append(GFFFeature(
                seqid=seqid,
                source=source,
                feature_type=ftype,
                start=start,
                end=end,
                score=score,
                strand=strand,
                phase=phase,
                attributes=attrs,
            ))

    return features


# ---------------------------------------------------------------------------
# Build gene models (hierarchical structure)
# ---------------------------------------------------------------------------

def build_gene_models(features: List[GFFFeature]) -> List[GeneModel]:
    """Assemble hierarchical gene models from flat GFF3 features.

    Links exon and CDS features to their parent genes via the mRNA Parent chain.
    """
    # Index: feature ID -> feature
    id_index: Dict[str, GFFFeature] = {}
    for f in features:
        if f.feature_id:
            id_index[f.feature_id] = f

    # Collect genes
    gene_features = [f for f in features if f.feature_type == "gene"]
    models: Dict[str, GeneModel] = {}
    for gf in gene_features:
        models[gf.feature_id] = GeneModel(gf)

    # Map mRNA -> gene
    mrna_to_gene: Dict[str, str] = {}
    for f in features:
        if f.feature_type == "mRNA" and f.parent in models:
            models[f.parent].mrnas.append(f)
            mrna_to_gene[f.feature_id] = f.parent

    # Map exons and CDS -> gene (via mRNA parent)
    for f in features:
        if f.feature_type in ("exon", "CDS"):
            parent_id = f.parent
            gene_id = mrna_to_gene.get(parent_id)
            if gene_id and gene_id in models:
                if f.feature_type == "exon":
                    models[gene_id].exons.append(f)
                else:
                    models[gene_id].cds.append(f)

    return list(models.values())


# ---------------------------------------------------------------------------
# Analysis functions
# ---------------------------------------------------------------------------

def compute_feature_type_distribution(features: List[GFFFeature]) -> Dict[str, int]:
    """Count occurrences of each feature type."""
    dist: Dict[str, int] = {}
    for f in features:
        dist[f.feature_type] = dist.get(f.feature_type, 0) + 1
    return dict(sorted(dist.items(), key=lambda x: -x[1]))


def compute_chromosome_summary(
    features: List[GFFFeature], gene_models: List[GeneModel]
) -> Dict[str, Dict[str, Any]]:
    """Compute per-chromosome statistics."""
    chrom_data: Dict[str, Dict[str, Any]] = {}

    for f in features:
        if f.seqid not in chrom_data:
            chrom_data[f.seqid] = {
                "total_features": 0,
                "genes": 0,
                "exons": 0,
                "cds": 0,
                "mrnas": 0,
            }
        chrom_data[f.seqid]["total_features"] += 1
        if f.feature_type == "gene":
            chrom_data[f.seqid]["genes"] += 1
        elif f.feature_type == "exon":
            chrom_data[f.seqid]["exons"] += 1
        elif f.feature_type == "CDS":
            chrom_data[f.seqid]["cds"] += 1
        elif f.feature_type == "mRNA":
            chrom_data[f.seqid]["mrnas"] += 1

    return dict(sorted(chrom_data.items()))


def find_longest_shortest_genes(
    gene_models: List[GeneModel],
) -> Tuple[Optional[GeneModel], Optional[GeneModel]]:
    """Find the longest and shortest gene models."""
    if not gene_models:
        return None, None
    longest = max(gene_models, key=lambda g: g.length)
    shortest = min(gene_models, key=lambda g: g.length)
    return longest, shortest


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_annotation_report(
    features: List[GFFFeature],
    gene_models: List[GeneModel],
    filepath: str,
) -> None:
    """Write a comprehensive text report summarising the annotation."""
    feature_dist = compute_feature_type_distribution(features)
    chrom_summary = compute_chromosome_summary(features, gene_models)
    longest, shortest = find_longest_shortest_genes(gene_models)

    total_genes = len(gene_models)
    total_exons = sum(gm.exon_count for gm in gene_models)
    total_cds = sum(gm.cds_count for gm in gene_models)
    avg_gene_len = (
        sum(gm.length for gm in gene_models) / total_genes if total_genes else 0
    )
    avg_exons = total_exons / total_genes if total_genes else 0
    avg_exon_len = (
        sum(gm.total_exon_length for gm in gene_models) / total_exons
        if total_exons else 0
    )

    # Gene length distribution buckets
    len_buckets = {"< 2 kb": 0, "2-5 kb": 0, "5-10 kb": 0, "> 10 kb": 0}
    for gm in gene_models:
        bp = gm.length
        if bp < 2000:
            len_buckets["< 2 kb"] += 1
        elif bp < 5000:
            len_buckets["2-5 kb"] += 1
        elif bp < 10000:
            len_buckets["5-10 kb"] += 1
        else:
            len_buckets["> 10 kb"] += 1

    # Strand distribution
    plus_strand = sum(1 for gm in gene_models if gm.gene.strand == "+")
    minus_strand = total_genes - plus_strand

    lines: List[str] = []
    lines.append("=" * 65)
    lines.append("  Genome Annotation Summary Report")
    lines.append("=" * 65)
    lines.append("")
    lines.append("INPUT FILE STATISTICS")
    lines.append(f"  Total feature lines parsed : {len(features)}")
    lines.append(f"  Chromosomes / scaffolds    : {len(chrom_summary)}")
    lines.append("")

    lines.append("-" * 65)
    lines.append("GENE STATISTICS")
    lines.append("-" * 65)
    lines.append(f"  Total genes                : {total_genes}")
    lines.append(f"  Total exons                : {total_exons}")
    lines.append(f"  Total CDS features         : {total_cds}")
    lines.append(f"  Average gene length        : {avg_gene_len:,.0f} bp")
    lines.append(f"  Average exons per gene     : {avg_exons:.1f}")
    lines.append(f"  Average exon length        : {avg_exon_len:,.0f} bp")
    lines.append(f"  Genes on + strand          : {plus_strand}")
    lines.append(f"  Genes on - strand          : {minus_strand}")
    lines.append("")

    if longest:
        lines.append(f"  Longest gene  : {longest.gene_name} "
                      f"({longest.chromosome}, {longest.length:,} bp, "
                      f"{longest.exon_count} exons)")
    if shortest:
        lines.append(f"  Shortest gene : {shortest.gene_name} "
                      f"({shortest.chromosome}, {shortest.length:,} bp, "
                      f"{shortest.exon_count} exons)")
    lines.append("")

    lines.append("-" * 65)
    lines.append("GENE LENGTH DISTRIBUTION")
    lines.append("-" * 65)
    for bucket, count in len_buckets.items():
        bar = "#" * count
        lines.append(f"  {bucket:>8} : {count:>3}  {bar}")
    lines.append("")

    lines.append("-" * 65)
    lines.append("FEATURE TYPE DISTRIBUTION")
    lines.append("-" * 65)
    for ftype, count in feature_dist.items():
        lines.append(f"  {ftype:<12} : {count}")
    lines.append("")

    lines.append("-" * 65)
    lines.append("PER-CHROMOSOME SUMMARY")
    lines.append("-" * 65)
    lines.append(
        f"  {'Chromosome':<12} {'Genes':>6} {'Exons':>7} {'CDS':>6} "
        f"{'mRNAs':>7} {'Total':>7}"
    )
    lines.append("  " + "-" * 50)
    for chrom, stats in chrom_summary.items():
        lines.append(
            f"  {chrom:<12} {stats['genes']:>6} {stats['exons']:>7} "
            f"{stats['cds']:>6} {stats['mrnas']:>7} {stats['total_features']:>7}"
        )
    lines.append("")

    lines.append("-" * 65)
    lines.append("ALL GENES DETAIL")
    lines.append("-" * 65)
    lines.append(
        f"  {'Gene':<10} {'Chrom':<7} {'Start':>8} {'End':>8} "
        f"{'Length':>8} {'Strand':<7} {'Exons':>6} {'CDS':>5}"
    )
    lines.append("  " + "-" * 60)
    for gm in sorted(gene_models, key=lambda g: (g.chromosome, g.gene.start)):
        lines.append(
            f"  {gm.gene_name:<10} {gm.chromosome:<7} {gm.gene.start:>8,} "
            f"{gm.gene.end:>8,} {gm.length:>8,} {gm.gene.strand:<7} "
            f"{gm.exon_count:>6} {gm.cds_count:>5}"
        )
    lines.append("")
    lines.append("=" * 65)
    lines.append("  End of Report")
    lines.append("=" * 65)

    report = "\n".join(lines) + "\n"
    with open(filepath, "w") as fh:
        fh.write(report)
    print(f"  -> {filepath}")


def write_gene_summary_csv(gene_models: List[GeneModel], filepath: str) -> None:
    """Write per-gene statistics to a CSV file."""
    fieldnames = [
        "gene_id", "name", "chromosome", "start", "end", "length",
        "strand", "exon_count", "cds_count", "total_exon_length", "total_cds_length",
    ]
    with open(filepath, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for gm in sorted(gene_models, key=lambda g: (g.chromosome, g.gene.start)):
            writer.writerow({
                "gene_id": gm.gene_id,
                "name": gm.gene_name,
                "chromosome": gm.chromosome,
                "start": gm.gene.start,
                "end": gm.gene.end,
                "length": gm.length,
                "strand": gm.gene.strand,
                "exon_count": gm.exon_count,
                "cds_count": gm.cds_count,
                "total_exon_length": gm.total_exon_length,
                "total_cds_length": gm.total_cds_length,
            })
    print(f"  -> {filepath}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Entry point for the genome annotation parser."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)

    gff_file = os.path.join(project_dir, "data", "sample_annotation.gff3")
    output_dir = os.path.join(project_dir, "output")
    os.makedirs(output_dir, exist_ok=True)

    print("=" * 65)
    print("  Genome Annotation Parser (GFF3)")
    print("=" * 65)

    # Step 1 — Parse
    print("\n[1/3] Parsing GFF3 file ...")
    features = parse_gff3(gff_file)
    print(f"  Parsed {len(features)} feature lines.")

    # Step 2 — Build gene models
    print("\n[2/3] Building gene models ...")
    gene_models = build_gene_models(features)
    print(f"  Assembled {len(gene_models)} gene models.")

    gene_count = len(gene_models)
    exon_count = sum(gm.exon_count for gm in gene_models)
    cds_count = sum(gm.cds_count for gm in gene_models)
    print(f"  Total exons: {exon_count}  |  Total CDS: {cds_count}")

    longest, shortest = find_longest_shortest_genes(gene_models)
    if longest:
        print(f"  Longest gene:  {longest.gene_name} ({longest.length:,} bp)")
    if shortest:
        print(f"  Shortest gene: {shortest.gene_name} ({shortest.length:,} bp)")

    # Step 3 — Write outputs
    print("\n[3/3] Writing output files ...")
    write_annotation_report(
        features, gene_models,
        os.path.join(output_dir, "annotation_report.txt"),
    )
    write_gene_summary_csv(
        gene_models,
        os.path.join(output_dir, "gene_summary.csv"),
    )

    print("\nDone. Check the output/ directory for results.\n")


if __name__ == "__main__":
    main()
