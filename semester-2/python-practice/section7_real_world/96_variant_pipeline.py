"""
Problem 96: Mini Variant Analysis Pipeline

Build a complete variant analysis pipeline:
  1. Read VCF data
  2. Filter by quality, depth, allele frequency
  3. Annotate with gene/impact information
  4. Generate a summary report

This simulates the workflow a bioinformatician runs daily.
"""

from typing import Generator, Optional
from collections import defaultdict


# ---------------------------------------------------------------------------
# Step 1: Parse VCF data
# ---------------------------------------------------------------------------

def parse_vcf_records(vcf_lines: list[str]) -> Generator[dict, None, None]:
    """Parse VCF-formatted lines into variant dictionaries.

    Args:
        vcf_lines: Lines from a VCF file (including headers).

    Yields:
        Variant dict with parsed fields.
    """
    for line in vcf_lines:
        line = line.strip()
        if line.startswith("#") or not line:
            continue
        fields = line.split("\t")
        if len(fields) < 8:
            continue

        # Parse INFO field into a dictionary
        info_dict = {}
        for item in fields[7].split(";"):
            if "=" in item:
                k, v = item.split("=", 1)
                info_dict[k] = v
            else:
                info_dict[item] = "True"

        yield {
            "chrom": fields[0],
            "pos": int(fields[1]),
            "id": fields[2],
            "ref": fields[3],
            "alt": fields[4],
            "qual": float(fields[5]) if fields[5] != "." else 0.0,
            "filter": fields[6],
            "info": info_dict,
            "raw_info": fields[7],
        }


# ---------------------------------------------------------------------------
# Step 2: Filter variants
# ---------------------------------------------------------------------------

def filter_variants(
    variants: list[dict],
    min_qual: float = 30.0,
    min_depth: int = 10,
    max_af: float = 1.0,
    min_af: float = 0.0,
    pass_only: bool = True,
) -> list[dict]:
    """Filter variants by quality metrics.

    Args:
        variants: List of variant dicts.
        min_qual: Minimum QUAL score.
        min_depth: Minimum read depth (DP in INFO).
        max_af: Maximum allele frequency.
        min_af: Minimum allele frequency.
        pass_only: Only keep PASS variants.

    Returns:
        Filtered list of variants.
    """
    filtered = []
    for var in variants:
        # Quality filter
        if var["qual"] < min_qual:
            continue

        # PASS filter
        if pass_only and var["filter"] not in ("PASS", "."):
            continue

        # Depth filter
        dp = int(var["info"].get("DP", 0))
        if dp < min_depth:
            continue

        # Allele frequency filter
        af = float(var["info"].get("AF", 0))
        if not (min_af <= af <= max_af):
            continue

        filtered.append(var)
    return filtered


# ---------------------------------------------------------------------------
# Step 3: Annotate variants
# ---------------------------------------------------------------------------

# Simple annotation database (gene regions and impact prediction)
GENE_ANNOTATIONS = [
    {"chrom": "chr17", "start": 7668402, "end": 7687550, "gene": "TP53", "type": "tumor_suppressor"},
    {"chrom": "chr17", "start": 43044295, "end": 43170245, "gene": "BRCA1", "type": "tumor_suppressor"},
    {"chrom": "chr7", "start": 55019017, "end": 55211628, "gene": "EGFR", "type": "oncogene"},
    {"chrom": "chr12", "start": 25204789, "end": 25250936, "gene": "KRAS", "type": "oncogene"},
    {"chrom": "chr3", "start": 179148114, "end": 179240093, "gene": "PIK3CA", "type": "oncogene"},
]


def annotate_variant(variant: dict) -> dict:
    """Add gene and impact annotations to a variant.

    Args:
        variant: Variant dict.

    Returns:
        Variant dict with added 'gene', 'gene_type', and 'impact' fields.
    """
    annotated = dict(variant)
    annotated["gene"] = "intergenic"
    annotated["gene_type"] = "N/A"

    for gene_region in GENE_ANNOTATIONS:
        if (variant["chrom"] == gene_region["chrom"]
                and gene_region["start"] <= variant["pos"] <= gene_region["end"]):
            annotated["gene"] = gene_region["gene"]
            annotated["gene_type"] = gene_region["type"]
            break

    # Simple impact prediction based on ref/alt lengths
    ref_len = len(variant["ref"])
    alt_len = len(variant["alt"])
    if ref_len == 1 and alt_len == 1:
        annotated["impact"] = "SNV"
    elif ref_len > alt_len:
        annotated["impact"] = "deletion"
    elif alt_len > ref_len:
        annotated["impact"] = "insertion"
    else:
        annotated["impact"] = "MNV"

    return annotated


def annotate_all(variants: list[dict]) -> list[dict]:
    """Annotate all variants in a list.

    Args:
        variants: List of variant dicts.

    Returns:
        List of annotated variant dicts.
    """
    return [annotate_variant(v) for v in variants]


# ---------------------------------------------------------------------------
# Step 4: Generate report
# ---------------------------------------------------------------------------

def generate_report(variants: list[dict]) -> str:
    """Generate a summary report of variant analysis results.

    Args:
        variants: List of annotated variant dicts.

    Returns:
        Multi-line report string.
    """
    lines = []
    lines.append("=" * 60)
    lines.append("VARIANT ANALYSIS REPORT")
    lines.append("=" * 60)
    lines.append(f"Total variants analyzed: {len(variants)}")

    # Count by impact type
    impact_counts: dict[str, int] = defaultdict(int)
    for v in variants:
        impact_counts[v.get("impact", "unknown")] += 1
    lines.append("\nVariant types:")
    for impact, count in sorted(impact_counts.items()):
        lines.append(f"  {impact}: {count}")

    # Count by gene
    gene_counts: dict[str, int] = defaultdict(int)
    for v in variants:
        gene_counts[v.get("gene", "unknown")] += 1
    lines.append("\nVariants per gene:")
    for gene, count in sorted(gene_counts.items(), key=lambda x: x[1], reverse=True):
        lines.append(f"  {gene}: {count}")

    # Highlight clinically relevant variants
    lines.append("\nClinically relevant (in known cancer genes):")
    clinical = [v for v in variants if v.get("gene_type") in ("tumor_suppressor", "oncogene")]
    if clinical:
        for v in clinical:
            lines.append(
                f"  {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} "
                f"in {v['gene']} ({v['gene_type']}) [{v['impact']}] "
                f"AF={v['info'].get('AF', 'N/A')}"
            )
    else:
        lines.append("  None found")

    # Quality summary
    quals = [v["qual"] for v in variants]
    if quals:
        lines.append(f"\nQuality: min={min(quals):.1f}, max={max(quals):.1f}, "
                      f"mean={sum(quals)/len(quals):.1f}")

    lines.append("=" * 60)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Full pipeline
# ---------------------------------------------------------------------------

def run_pipeline(
    vcf_lines: list[str],
    min_qual: float = 30.0,
    min_depth: int = 10,
) -> str:
    """Run the complete variant analysis pipeline.

    Args:
        vcf_lines: Raw VCF file lines.
        min_qual: Minimum quality score.
        min_depth: Minimum read depth.

    Returns:
        Report string.
    """
    # Step 1: Parse
    raw_variants = list(parse_vcf_records(vcf_lines))
    print(f"Step 1 - Parsed: {len(raw_variants)} variants")

    # Step 2: Filter
    filtered = filter_variants(raw_variants, min_qual=min_qual, min_depth=min_depth)
    print(f"Step 2 - After filtering: {len(filtered)} variants (removed {len(raw_variants) - len(filtered)})")

    # Step 3: Annotate
    annotated = annotate_all(filtered)
    print(f"Step 3 - Annotated: {len(annotated)} variants")

    # Step 4: Report
    report = generate_report(annotated)
    print("Step 4 - Report generated")

    return report


if __name__ == "__main__":
    # Sample VCF data
    vcf_data = [
        "##fileformat=VCFv4.2",
        "##INFO=<ID=DP,Number=1,Type=Integer>",
        "##INFO=<ID=AF,Number=1,Type=Float>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "chr17\t7675088\trs28934578\tG\tA\t99\tPASS\tDP=50;AF=0.45",
        "chr17\t7674872\t.\tC\tT\t85\tPASS\tDP=35;AF=0.30",
        "chr17\t43091434\trs80357906\tA\tG\t75\tPASS\tDP=28;AF=0.50",
        "chr7\t55249071\trs121434568\tC\tT\t92\tPASS\tDP=60;AF=0.25",
        "chr12\t25398284\trs121913529\tC\tA\t88\tPASS\tDP=45;AF=0.15",
        "chr1\t100000\t.\tA\tG\t15\tLowQual\tDP=5;AF=0.10",   # will be filtered
        "chr3\t179218303\t.\tG\tT\t95\tPASS\tDP=55;AF=0.35",
        "chr17\t43094464\t.\tAG\tA\t70\tPASS\tDP=20;AF=0.40",  # deletion in BRCA1
        "chr7\t55259515\t.\tT\tTGG\t80\tPASS\tDP=40;AF=0.20",  # insertion in EGFR
        "chr5\t112175770\t.\tA\tG\t60\tPASS\tDP=25;AF=0.55",   # intergenic
        "chr2\t500000\t.\tC\tT\t10\tPASS\tDP=8;AF=0.05",       # low qual + low depth
    ]

    print("=== Running Variant Analysis Pipeline ===\n")
    report = run_pipeline(vcf_data, min_qual=30.0, min_depth=10)
    print(f"\n{report}")
