"""
Problem 113: Prioritize Variants Using Multiple Filters

Variant prioritization is the final step in clinical genomics:
filter thousands of variants down to a handful of candidates.

Filters applied (in order of typical importance):
  1. Quality: QUAL score, read depth
  2. Population frequency: rare variants (AF < 0.01)
  3. Functional impact: missense, nonsense, frameshift, splice
  4. Gene relevance: known disease genes
  5. Inheritance pattern: matches expected mode
  6. Conservation: conserved positions are more likely pathogenic
"""

from typing import Optional
from collections import defaultdict


# Known disease gene list (simplified)
DISEASE_GENES = {
    "BRCA1": {"disease": "Hereditary breast/ovarian cancer", "inheritance": "AD"},
    "BRCA2": {"disease": "Hereditary breast/ovarian cancer", "inheritance": "AD"},
    "TP53": {"disease": "Li-Fraumeni syndrome", "inheritance": "AD"},
    "CFTR": {"disease": "Cystic fibrosis", "inheritance": "AR"},
    "EGFR": {"disease": "Lung cancer (somatic)", "inheritance": "somatic"},
    "KRAS": {"disease": "Various cancers (somatic)", "inheritance": "somatic"},
    "MLH1": {"disease": "Lynch syndrome", "inheritance": "AD"},
    "PTEN": {"disease": "PTEN hamartoma syndrome", "inheritance": "AD"},
    "RB1": {"disease": "Retinoblastoma", "inheritance": "AD"},
}

# Impact severity ranking
IMPACT_SEVERITY = {
    "nonsense": 5,
    "frameshift": 5,
    "splice_donor": 4,
    "splice_acceptor": 4,
    "missense": 3,
    "in_frame_deletion": 2,
    "in_frame_insertion": 2,
    "splice_region": 2,
    "synonymous": 1,
    "5_UTR": 1,
    "3_UTR": 1,
    "intronic": 0,
    "intergenic": 0,
}


def filter_by_quality(
    variants: list[dict],
    min_qual: float = 30.0,
    min_depth: int = 10,
) -> list[dict]:
    """Filter variants by quality metrics.

    Args:
        variants: List of variant dicts.
        min_qual: Minimum quality score.
        min_depth: Minimum read depth.

    Returns:
        Filtered variants.
    """
    return [
        v for v in variants
        if v.get("qual", 0) >= min_qual and v.get("depth", 0) >= min_depth
    ]


def filter_by_frequency(
    variants: list[dict],
    max_af: float = 0.01,
) -> list[dict]:
    """Filter by population allele frequency (keep rare variants).

    Args:
        variants: List of variant dicts.
        max_af: Maximum allele frequency (e.g., 0.01 = 1%).

    Returns:
        Rare variants.
    """
    return [
        v for v in variants
        if v.get("population_af", 0) <= max_af
    ]


def filter_by_impact(
    variants: list[dict],
    min_severity: int = 2,
) -> list[dict]:
    """Filter by functional impact severity.

    Args:
        variants: List of variant dicts.
        min_severity: Minimum severity score (see IMPACT_SEVERITY).

    Returns:
        Functionally significant variants.
    """
    return [
        v for v in variants
        if IMPACT_SEVERITY.get(v.get("impact", ""), 0) >= min_severity
    ]


def filter_by_gene_list(
    variants: list[dict],
    gene_list: Optional[set[str]] = None,
) -> list[dict]:
    """Filter to keep only variants in specific genes.

    Args:
        variants: List of variant dicts.
        gene_list: Set of gene names (default: DISEASE_GENES).

    Returns:
        Variants in the gene list.
    """
    if gene_list is None:
        gene_list = set(DISEASE_GENES.keys())
    return [v for v in variants if v.get("gene", "") in gene_list]


def score_variant(variant: dict) -> float:
    """Calculate a composite prioritization score for a variant.

    Higher score = more likely pathogenic / more interesting.

    Args:
        variant: Variant dict.

    Returns:
        Prioritization score (0-100 scale).
    """
    score = 0.0

    # Impact severity (0-25 points)
    impact = variant.get("impact", "")
    severity = IMPACT_SEVERITY.get(impact, 0)
    score += severity * 5

    # Rarity (0-25 points): rarer = higher score
    af = variant.get("population_af", 0)
    if af == 0:
        score += 25
    elif af < 0.0001:
        score += 20
    elif af < 0.001:
        score += 15
    elif af < 0.01:
        score += 10
    elif af < 0.05:
        score += 5

    # Quality (0-15 points)
    qual = variant.get("qual", 0)
    if qual >= 100:
        score += 15
    elif qual >= 50:
        score += 10
    elif qual >= 30:
        score += 5

    # Disease gene (0-20 points)
    gene = variant.get("gene", "")
    if gene in DISEASE_GENES:
        score += 20

    # Conservation (0-15 points)
    conservation = variant.get("conservation_score", 0)
    score += min(conservation / 1.0 * 15, 15)

    return min(score, 100.0)


def prioritize_variants(
    variants: list[dict],
    min_qual: float = 30.0,
    min_depth: int = 10,
    max_af: float = 0.01,
    min_impact_severity: int = 2,
    gene_list: Optional[set[str]] = None,
) -> list[dict]:
    """Run the full prioritization pipeline.

    Args:
        variants: Raw variant list.
        min_qual: Quality cutoff.
        min_depth: Depth cutoff.
        max_af: Allele frequency cutoff.
        min_impact_severity: Impact cutoff.
        gene_list: Optional gene filter.

    Returns:
        Prioritized and scored variants, sorted by score descending.
    """
    print(f"  Input: {len(variants)} variants")

    # Step 1: Quality
    step1 = filter_by_quality(variants, min_qual, min_depth)
    print(f"  After quality filter (QUAL>={min_qual}, DP>={min_depth}): {len(step1)}")

    # Step 2: Frequency
    step2 = filter_by_frequency(step1, max_af)
    print(f"  After frequency filter (AF<={max_af}): {len(step2)}")

    # Step 3: Impact
    step3 = filter_by_impact(step2, min_impact_severity)
    print(f"  After impact filter (severity>={min_impact_severity}): {len(step3)}")

    # Step 4: Gene list (optional)
    if gene_list is not None:
        step4 = filter_by_gene_list(step3, gene_list)
        print(f"  After gene list filter: {len(step4)}")
    else:
        step4 = step3

    # Step 5: Score and rank
    scored = []
    for var in step4:
        var_copy = dict(var)
        var_copy["priority_score"] = score_variant(var)
        scored.append(var_copy)

    scored.sort(key=lambda v: v["priority_score"], reverse=True)
    return scored


if __name__ == "__main__":
    # Simulated variant data from a patient
    variants = [
        {"chrom": "chr17", "pos": 7675088, "ref": "G", "alt": "A", "gene": "TP53",
         "impact": "missense", "qual": 99, "depth": 50, "population_af": 0.0001,
         "conservation_score": 0.95},

        {"chrom": "chr17", "pos": 43091434, "ref": "A", "alt": "G", "gene": "BRCA1",
         "impact": "nonsense", "qual": 85, "depth": 35, "population_af": 0.0,
         "conservation_score": 1.0},

        {"chrom": "chr7", "pos": 55249071, "ref": "C", "alt": "T", "gene": "EGFR",
         "impact": "missense", "qual": 92, "depth": 60, "population_af": 0.005,
         "conservation_score": 0.88},

        {"chrom": "chr12", "pos": 25398284, "ref": "C", "alt": "A", "gene": "KRAS",
         "impact": "missense", "qual": 75, "depth": 40, "population_af": 0.0,
         "conservation_score": 0.99},

        # Common variant -- should be filtered
        {"chrom": "chr1", "pos": 100000, "ref": "A", "alt": "G", "gene": "GeneA",
         "impact": "synonymous", "qual": 99, "depth": 80, "population_af": 0.35,
         "conservation_score": 0.1},

        # Low quality -- should be filtered
        {"chrom": "chr2", "pos": 200000, "ref": "C", "alt": "T", "gene": "PTEN",
         "impact": "frameshift", "qual": 15, "depth": 5, "population_af": 0.0,
         "conservation_score": 0.9},

        # Intronic -- low impact
        {"chrom": "chr3", "pos": 300000, "ref": "G", "alt": "A", "gene": "MLH1",
         "impact": "intronic", "qual": 60, "depth": 30, "population_af": 0.002,
         "conservation_score": 0.3},

        # Rare missense in non-disease gene
        {"chrom": "chr5", "pos": 500000, "ref": "T", "alt": "C", "gene": "UNKNOWN1",
         "impact": "missense", "qual": 70, "depth": 25, "population_af": 0.001,
         "conservation_score": 0.7},

        # Splice variant
        {"chrom": "chr7", "pos": 117199644, "ref": "G", "alt": "A", "gene": "CFTR",
         "impact": "splice_donor", "qual": 88, "depth": 45, "population_af": 0.0002,
         "conservation_score": 0.92},

        # Common missense
        {"chrom": "chr11", "pos": 1100000, "ref": "A", "alt": "T", "gene": "GeneB",
         "impact": "missense", "qual": 95, "depth": 55, "population_af": 0.12,
         "conservation_score": 0.5},
    ]

    print("=== Variant Prioritization Pipeline ===\n")
    prioritized = prioritize_variants(
        variants,
        min_qual=30.0,
        min_depth=10,
        max_af=0.01,
        min_impact_severity=2,
    )

    print(f"\n=== Top Prioritized Variants ({len(prioritized)}) ===")
    for rank, var in enumerate(prioritized, 1):
        disease_info = DISEASE_GENES.get(var["gene"], {})
        disease = disease_info.get("disease", "")
        print(f"\n  Rank {rank}: Score = {var['priority_score']:.1f}")
        print(f"    {var['chrom']}:{var['pos']} {var['ref']}>{var['alt']}")
        print(f"    Gene: {var['gene']}, Impact: {var['impact']}")
        print(f"    AF: {var['population_af']}, QUAL: {var['qual']}, DP: {var['depth']}")
        if disease:
            print(f"    Disease association: {disease}")
