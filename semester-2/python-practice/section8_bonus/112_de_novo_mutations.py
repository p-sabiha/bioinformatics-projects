"""
Problem 112: Detect De Novo Mutations from Trio Data

A de novo mutation is present in the child but ABSENT in both parents.
These are new mutations that arose during gametogenesis or early
embryonic development.

Trio: child (proband) + mother + father
De novo criteria:
  - Child is heterozygous (0/1) or homozygous alt (1/1)
  - Mother is homozygous reference (0/0)
  - Father is homozygous reference (0/0)
  - Sufficient coverage in all three samples
"""

from typing import Optional


def parse_genotype(gt: str) -> tuple[int, int]:
    """Parse genotype string to allele integers.

    Args:
        gt: Genotype string like '0/1', '0|1', '1/1'.

    Returns:
        Tuple of (allele1, allele2) as integers.
    """
    sep = "|" if "|" in gt else "/"
    parts = gt.split(sep)
    return (int(parts[0]), int(parts[1]))


def is_de_novo(
    child_gt: str,
    mother_gt: str,
    father_gt: str,
) -> bool:
    """Check if a variant is de novo (present in child, absent in parents).

    Args:
        child_gt: Child's genotype.
        mother_gt: Mother's genotype.
        father_gt: Father's genotype.

    Returns:
        True if the variant is de novo.
    """
    c1, c2 = parse_genotype(child_gt)
    m1, m2 = parse_genotype(mother_gt)
    f1, f2 = parse_genotype(father_gt)

    # Child must carry at least one alt allele
    child_has_alt = c1 > 0 or c2 > 0
    # Both parents must be homozygous reference
    mother_is_ref = m1 == 0 and m2 == 0
    father_is_ref = f1 == 0 and f2 == 0

    return child_has_alt and mother_is_ref and father_is_ref


def classify_inheritance(
    child_gt: str,
    mother_gt: str,
    father_gt: str,
) -> str:
    """Classify the inheritance pattern of a variant.

    Args:
        child_gt: Child's genotype.
        mother_gt: Mother's genotype.
        father_gt: Father's genotype.

    Returns:
        Inheritance classification string.
    """
    c1, c2 = parse_genotype(child_gt)
    m1, m2 = parse_genotype(mother_gt)
    f1, f2 = parse_genotype(father_gt)

    child_has_alt = c1 > 0 or c2 > 0
    mother_has_alt = m1 > 0 or m2 > 0
    father_has_alt = f1 > 0 or f2 > 0

    if not child_has_alt:
        return "reference (no variant in child)"

    if not mother_has_alt and not father_has_alt:
        return "de_novo"
    elif mother_has_alt and not father_has_alt:
        return "maternal"
    elif father_has_alt and not mother_has_alt:
        return "paternal"
    elif mother_has_alt and father_has_alt:
        return "biparental"
    else:
        return "unknown"


def detect_de_novo_variants(
    trio_variants: list[dict],
    min_child_depth: int = 10,
    min_parent_depth: int = 10,
    min_child_alt_reads: int = 3,
) -> list[dict]:
    """Detect de novo mutations from trio variant data.

    Args:
        trio_variants: List of variant dicts with child/mother/father genotypes.
        min_child_depth: Minimum read depth in child.
        min_parent_depth: Minimum read depth in each parent.
        min_child_alt_reads: Minimum alt-supporting reads in child.

    Returns:
        List of de novo variant dicts with confidence scores.
    """
    de_novo_variants = []

    for var in trio_variants:
        child_gt = var.get("child_gt", "0/0")
        mother_gt = var.get("mother_gt", "0/0")
        father_gt = var.get("father_gt", "0/0")

        if not is_de_novo(child_gt, mother_gt, father_gt):
            continue

        # Quality checks
        child_dp = var.get("child_dp", 0)
        mother_dp = var.get("mother_dp", 0)
        father_dp = var.get("father_dp", 0)
        child_alt_reads = var.get("child_alt_reads", 0)

        passes_depth = (child_dp >= min_child_depth
                        and mother_dp >= min_parent_depth
                        and father_dp >= min_parent_depth)
        passes_alt_reads = child_alt_reads >= min_child_alt_reads

        # Confidence scoring
        confidence = "low"
        if passes_depth and passes_alt_reads:
            if child_dp >= 20 and mother_dp >= 20 and father_dp >= 20:
                confidence = "high"
            else:
                confidence = "medium"

        # Allele balance check (should be ~0.5 for het de novo)
        allele_balance = child_alt_reads / child_dp if child_dp > 0 else 0

        de_novo_variants.append({
            **var,
            "inheritance": "de_novo",
            "confidence": confidence,
            "passes_depth": passes_depth,
            "passes_alt_reads": passes_alt_reads,
            "allele_balance": allele_balance,
        })

    return de_novo_variants


def generate_trio_report(
    trio_variants: list[dict],
    de_novo_results: list[dict],
) -> str:
    """Generate a report of trio analysis results.

    Args:
        trio_variants: All trio variants.
        de_novo_results: Detected de novo variants.

    Returns:
        Report string.
    """
    lines = []
    lines.append("=" * 60)
    lines.append("TRIO DE NOVO MUTATION ANALYSIS REPORT")
    lines.append("=" * 60)
    lines.append(f"Total variants analyzed: {len(trio_variants)}")

    # Classify all variants
    inheritance_counts = {}
    for var in trio_variants:
        inh = classify_inheritance(
            var.get("child_gt", "0/0"),
            var.get("mother_gt", "0/0"),
            var.get("father_gt", "0/0"),
        )
        inheritance_counts[inh] = inheritance_counts.get(inh, 0) + 1

    lines.append("\nInheritance breakdown:")
    for inh, count in sorted(inheritance_counts.items()):
        lines.append(f"  {inh:>20}: {count}")

    lines.append(f"\nDe novo variants: {len(de_novo_results)}")
    high_conf = [v for v in de_novo_results if v["confidence"] == "high"]
    lines.append(f"  High confidence: {len(high_conf)}")

    if de_novo_results:
        lines.append("\nDe novo variant details:")
        for v in de_novo_results:
            lines.append(
                f"  {v.get('chrom', '?')}:{v.get('pos', '?')} "
                f"{v.get('ref', '?')}>{v.get('alt', '?')} "
                f"gene={v.get('gene', 'N/A')} "
                f"[{v['confidence']}]"
            )
            lines.append(
                f"    Child: {v.get('child_gt', '?')} (DP={v.get('child_dp', '?')}, "
                f"alt_reads={v.get('child_alt_reads', '?')}, "
                f"AB={v['allele_balance']:.2f})"
            )
            lines.append(
                f"    Mother: {v.get('mother_gt', '?')} (DP={v.get('mother_dp', '?')})"
            )
            lines.append(
                f"    Father: {v.get('father_gt', '?')} (DP={v.get('father_dp', '?')})"
            )

    lines.append("=" * 60)
    return "\n".join(lines)


if __name__ == "__main__":
    # Simulated trio variant data
    trio_variants = [
        # De novo - high confidence
        {"chrom": "chr17", "pos": 7675088, "ref": "G", "alt": "A", "gene": "TP53",
         "child_gt": "0/1", "mother_gt": "0/0", "father_gt": "0/0",
         "child_dp": 45, "mother_dp": 38, "father_dp": 42, "child_alt_reads": 20},

        # De novo - low depth in parents
        {"chrom": "chr7", "pos": 55249071, "ref": "C", "alt": "T", "gene": "EGFR",
         "child_gt": "0/1", "mother_gt": "0/0", "father_gt": "0/0",
         "child_dp": 30, "mother_dp": 8, "father_dp": 6, "child_alt_reads": 12},

        # Inherited from mother
        {"chrom": "chr17", "pos": 43091434, "ref": "A", "alt": "G", "gene": "BRCA1",
         "child_gt": "0/1", "mother_gt": "0/1", "father_gt": "0/0",
         "child_dp": 50, "mother_dp": 45, "father_dp": 40, "child_alt_reads": 25},

        # Inherited from father
        {"chrom": "chr12", "pos": 25398284, "ref": "C", "alt": "A", "gene": "KRAS",
         "child_gt": "0/1", "mother_gt": "0/0", "father_gt": "0/1",
         "child_dp": 35, "mother_dp": 30, "father_dp": 28, "child_alt_reads": 18},

        # Biparental (both parents heterozygous, child homozygous)
        {"chrom": "chr7", "pos": 117199644, "ref": "C", "alt": "T", "gene": "CFTR",
         "child_gt": "1/1", "mother_gt": "0/1", "father_gt": "0/1",
         "child_dp": 40, "mother_dp": 35, "father_dp": 32, "child_alt_reads": 40},

        # De novo - but low alt reads (potential artifact)
        {"chrom": "chr1", "pos": 1234567, "ref": "A", "alt": "G", "gene": "GeneX",
         "child_gt": "0/1", "mother_gt": "0/0", "father_gt": "0/0",
         "child_dp": 25, "mother_dp": 20, "father_dp": 18, "child_alt_reads": 2},

        # Not a variant in child
        {"chrom": "chr2", "pos": 2345678, "ref": "T", "alt": "C", "gene": "GeneY",
         "child_gt": "0/0", "mother_gt": "0/1", "father_gt": "0/0",
         "child_dp": 30, "mother_dp": 25, "father_dp": 22, "child_alt_reads": 0},
    ]

    print("=== De Novo Mutation Detection ===\n")

    # Classify all variants
    print("--- Inheritance Classification ---")
    for var in trio_variants:
        inh = classify_inheritance(var["child_gt"], var["mother_gt"], var["father_gt"])
        print(f"  {var['gene']:>8} {var['chrom']}:{var['pos']} -> {inh}")

    # Detect de novo variants
    print("\n--- De Novo Detection with Quality Filters ---")
    de_novo = detect_de_novo_variants(
        trio_variants,
        min_child_depth=10,
        min_parent_depth=10,
        min_child_alt_reads=3,
    )
    print(f"De novo variants found: {len(de_novo)}")
    for v in de_novo:
        print(f"  {v['gene']} {v['chrom']}:{v['pos']} [{v['confidence']}] "
              f"AB={v['allele_balance']:.2f}")

    # Full report
    print()
    report = generate_trio_report(trio_variants, de_novo)
    print(report)
