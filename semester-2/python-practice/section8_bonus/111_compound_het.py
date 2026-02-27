"""
Problem 111: Identify Compound Heterozygous Variants in a Gene

A compound heterozygous (compound het) occurs when an individual
has two different heterozygous variants in the same gene, one on
each chromosome copy (in trans). If both variants are damaging,
this can cause autosomal recessive disease.

Requirements for compound het:
1. Two or more heterozygous variants in the same gene
2. Variants are on different alleles (in trans -- needs phasing or trio data)
3. For recessive disease: both variants should be damaging
"""

from collections import defaultdict
from typing import Optional


def parse_genotype(gt_string: str) -> tuple[str, str]:
    """Parse a VCF-style genotype string.

    Args:
        gt_string: Genotype like '0/1', '1/1', '0|1', etc.

    Returns:
        Tuple of (allele1, allele2).
    """
    sep = "|" if "|" in gt_string else "/"
    parts = gt_string.split(sep)
    return (parts[0], parts[1])


def is_heterozygous(gt_string: str) -> bool:
    """Check if a genotype is heterozygous.

    Args:
        gt_string: Genotype string like '0/1'.

    Returns:
        True if heterozygous.
    """
    a1, a2 = parse_genotype(gt_string)
    return a1 != a2


def find_compound_hets(
    variants: list[dict],
    sample_field: str = "genotype",
) -> dict[str, list[list[dict]]]:
    """Find compound heterozygous variant pairs in each gene.

    Args:
        variants: List of variant dicts with 'gene', 'genotype' keys.
        sample_field: Name of the genotype field.

    Returns:
        Dict mapping gene -> list of compound het pairs.
    """
    # Group heterozygous variants by gene
    gene_het_variants: dict[str, list[dict]] = defaultdict(list)
    for var in variants:
        if is_heterozygous(var.get(sample_field, "0/0")):
            gene = var.get("gene", "unknown")
            gene_het_variants[gene].append(var)

    # Find genes with 2+ het variants (potential compound hets)
    compound_hets: dict[str, list[list[dict]]] = {}
    for gene, het_vars in gene_het_variants.items():
        if len(het_vars) >= 2:
            # Generate all pairs
            pairs = []
            for i in range(len(het_vars)):
                for j in range(i + 1, len(het_vars)):
                    pairs.append([het_vars[i], het_vars[j]])
            compound_hets[gene] = pairs

    return compound_hets


def check_trans_configuration(
    variant1: dict,
    variant2: dict,
    mother_field: str = "mother_gt",
    father_field: str = "father_gt",
) -> dict:
    """Check if two variants are in trans using parental genotypes.

    In trans = one variant from mother, other from father.
    In cis = both variants from the same parent.

    Args:
        variant1: First variant with parental genotypes.
        variant2: Second variant with parental genotypes.
        mother_field: Key for mother's genotype.
        father_field: Key for father's genotype.

    Returns:
        Dict with phase determination.
    """
    m1_het = is_heterozygous(variant1.get(mother_field, "0/0"))
    f1_het = is_heterozygous(variant1.get(father_field, "0/0"))
    m2_het = is_heterozygous(variant2.get(mother_field, "0/0"))
    f2_het = is_heterozygous(variant2.get(father_field, "0/0"))

    m1_has = variant1.get(mother_field, "0/0") != "0/0"
    f1_has = variant1.get(father_field, "0/0") != "0/0"
    m2_has = variant2.get(mother_field, "0/0") != "0/0"
    f2_has = variant2.get(father_field, "0/0") != "0/0"

    # Determine phase
    # Trans: var1 from one parent, var2 from the other
    if m1_has and not f1_has and f2_has and not m2_has:
        return {"phase": "trans", "var1_from": "mother", "var2_from": "father", "confidence": "high"}
    elif f1_has and not m1_has and m2_has and not f2_has:
        return {"phase": "trans", "var1_from": "father", "var2_from": "mother", "confidence": "high"}
    # Cis: both from same parent
    elif m1_has and not f1_has and m2_has and not f2_has:
        return {"phase": "cis", "both_from": "mother", "confidence": "high"}
    elif f1_has and not m1_has and f2_has and not m2_has:
        return {"phase": "cis", "both_from": "father", "confidence": "high"}
    # Both parents are carriers of both -- cannot determine without read-based phasing
    elif m1_has and f1_has:
        return {"phase": "unknown", "reason": "both parents carry variant 1", "confidence": "low"}
    else:
        return {"phase": "unknown", "reason": "insufficient parental data", "confidence": "low"}


def prioritize_compound_hets(
    compound_het_pairs: list[list[dict]],
    require_damaging: bool = True,
) -> list[dict]:
    """Prioritize compound het pairs by predicted impact.

    Args:
        compound_het_pairs: List of variant pairs.
        require_damaging: If True, both variants must be damaging.

    Returns:
        List of prioritized compound het results.
    """
    damaging_impacts = {"missense", "nonsense", "frameshift", "splice"}

    results = []
    for pair in compound_het_pairs:
        v1, v2 = pair
        v1_impact = v1.get("impact", "unknown")
        v2_impact = v2.get("impact", "unknown")
        v1_damaging = v1_impact in damaging_impacts
        v2_damaging = v2_impact in damaging_impacts

        if require_damaging and not (v1_damaging and v2_damaging):
            continue

        # Score based on severity
        severity_order = {"nonsense": 4, "frameshift": 4, "splice": 3, "missense": 2, "silent": 0}
        score = severity_order.get(v1_impact, 1) + severity_order.get(v2_impact, 1)

        results.append({
            "variant1": v1,
            "variant2": v2,
            "both_damaging": v1_damaging and v2_damaging,
            "score": score,
        })

    results.sort(key=lambda x: x["score"], reverse=True)
    return results


if __name__ == "__main__":
    # Sample variants for a patient (proband)
    variants = [
        # TP53 - two het variants (potential compound het)
        {"gene": "TP53", "chrom": "chr17", "pos": 7675088, "ref": "G", "alt": "A",
         "genotype": "0/1", "impact": "missense",
         "mother_gt": "0/1", "father_gt": "0/0"},
        {"gene": "TP53", "chrom": "chr17", "pos": 7674872, "ref": "C", "alt": "T",
         "genotype": "0/1", "impact": "nonsense",
         "mother_gt": "0/0", "father_gt": "0/1"},

        # BRCA1 - two het variants (compound het, but cis)
        {"gene": "BRCA1", "chrom": "chr17", "pos": 43091434, "ref": "A", "alt": "G",
         "genotype": "0/1", "impact": "missense",
         "mother_gt": "0/1", "father_gt": "0/0"},
        {"gene": "BRCA1", "chrom": "chr17", "pos": 43094464, "ref": "G", "alt": "T",
         "genotype": "0/1", "impact": "frameshift",
         "mother_gt": "0/1", "father_gt": "0/0"},

        # CFTR - one het variant (not compound het)
        {"gene": "CFTR", "chrom": "chr7", "pos": 117199644, "ref": "CTT", "alt": "C",
         "genotype": "0/1", "impact": "frameshift",
         "mother_gt": "0/1", "father_gt": "0/0"},

        # EGFR - two het but one is silent
        {"gene": "EGFR", "chrom": "chr7", "pos": 55249071, "ref": "C", "alt": "T",
         "genotype": "0/1", "impact": "missense",
         "mother_gt": "0/1", "father_gt": "0/0"},
        {"gene": "EGFR", "chrom": "chr7", "pos": 55259515, "ref": "T", "alt": "G",
         "genotype": "0/1", "impact": "silent",
         "mother_gt": "0/0", "father_gt": "0/1"},

        # Homozygous -- not compound het
        {"gene": "KRAS", "chrom": "chr12", "pos": 25398284, "ref": "C", "alt": "A",
         "genotype": "1/1", "impact": "missense",
         "mother_gt": "0/1", "father_gt": "0/1"},
    ]

    # --- Find compound hets ---
    print("=== Compound Heterozygous Variant Detection ===\n")

    comp_hets = find_compound_hets(variants)
    print(f"Genes with potential compound hets: {list(comp_hets.keys())}\n")

    for gene, pairs in comp_hets.items():
        print(f"Gene: {gene}")
        for pair_idx, pair in enumerate(pairs):
            v1, v2 = pair
            print(f"  Pair {pair_idx + 1}:")
            print(f"    Var1: {v1['chrom']}:{v1['pos']} {v1['ref']}>{v1['alt']} ({v1['impact']})")
            print(f"    Var2: {v2['chrom']}:{v2['pos']} {v2['ref']}>{v2['alt']} ({v2['impact']})")

            # Check phase
            phase = check_trans_configuration(v1, v2)
            print(f"    Phase: {phase['phase']} (confidence: {phase['confidence']})")
            if phase["phase"] == "trans":
                print(f"      -> Var1 from {phase['var1_from']}, Var2 from {phase['var2_from']}")
                print(f"      -> TRUE compound heterozygous")
            elif phase["phase"] == "cis":
                print(f"      -> Both from {phase['both_from']}")
                print(f"      -> NOT compound het (both on same allele)")
        print()

    # --- Prioritize compound hets ---
    print("=== Prioritized Compound Hets (both damaging) ===")
    all_pairs = []
    for pairs in comp_hets.values():
        all_pairs.extend(pairs)

    prioritized = prioritize_compound_hets(all_pairs, require_damaging=True)
    if prioritized:
        for result in prioritized:
            v1 = result["variant1"]
            v2 = result["variant2"]
            print(f"\n  {v1['gene']}: score={result['score']}")
            print(f"    {v1['chrom']}:{v1['pos']} ({v1['impact']}) + "
                  f"{v2['chrom']}:{v2['pos']} ({v2['impact']})")
    else:
        print("  No compound hets with both variants damaging")

    # Also show all pairs without damaging filter
    print("\n=== All Compound Het Pairs (including non-damaging) ===")
    all_prioritized = prioritize_compound_hets(all_pairs, require_damaging=False)
    for result in all_prioritized:
        v1 = result["variant1"]
        v2 = result["variant2"]
        flag = " [BOTH DAMAGING]" if result["both_damaging"] else ""
        print(f"  {v1['gene']}: {v1['impact']} + {v2['impact']} (score={result['score']}){flag}")
