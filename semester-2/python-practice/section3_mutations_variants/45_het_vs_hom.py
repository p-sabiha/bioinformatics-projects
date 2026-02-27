"""
Problem 45: Identify Heterozygous vs Homozygous Variants from Genotype Field

Biological Context:
    Humans are diploid — they carry two copies of each chromosome (one from
    each parent). A variant genotype can be:

      - Homozygous Reference (0/0): both alleles match the reference
      - Heterozygous (0/1 or 0/2): one reference allele, one alternate allele
      - Homozygous Alternate (1/1): both alleles are the alternate
      - Multi-allelic heterozygous (1/2): two different alternate alleles

    In VCF files, the GT (genotype) field encodes this using numbers separated
    by '/' (unphased) or '|' (phased). '0' = reference, '1' = first ALT,
    '2' = second ALT, etc.

    The ratio of heterozygous to homozygous variants (het/hom ratio) is a key
    quality metric. For whole-genome data, a typical het/hom ratio is ~1.5-2.0.

Task:
    Classify variants as heterozygous or homozygous from VCF genotype data.
"""

import re


def parse_genotype(gt_str: str) -> dict:
    """
    Parse a VCF GT field and classify it.

    Args:
        gt_str: Genotype string (e.g., '0/1', '1/1', '0|1', '1/2', './.').

    Returns:
        Dict with keys:
            - 'alleles': tuple of allele indices
            - 'is_het': True if heterozygous
            - 'is_hom_ref': True if homozygous reference
            - 'is_hom_alt': True if homozygous alternate
            - 'classification': string label
    """
    # Split on / or |
    parts = re.split(r'[/|]', gt_str)

    # Handle missing genotypes
    if "." in parts:
        return {
            "alleles": tuple(parts),
            "is_het": False,
            "is_hom_ref": False,
            "is_hom_alt": False,
            "classification": "missing",
        }

    alleles = tuple(int(a) for a in parts)

    if alleles[0] == alleles[1]:
        if alleles[0] == 0:
            classification = "hom_ref"
        else:
            classification = "hom_alt"
        is_het = False
        is_hom_ref = (alleles[0] == 0)
        is_hom_alt = (alleles[0] != 0)
    else:
        classification = "het"
        is_het = True
        is_hom_ref = False
        is_hom_alt = False

    return {
        "alleles": alleles,
        "is_het": is_het,
        "is_hom_ref": is_hom_ref,
        "is_hom_alt": is_hom_alt,
        "classification": classification,
    }


def classify_vcf_genotypes(vcf_text: str) -> list[dict]:
    """
    Parse VCF and classify genotypes for each variant.

    Args:
        vcf_text: VCF content as a string.

    Returns:
        List of variant records with genotype classification added.
    """
    results = []
    columns = []

    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if line.startswith("##") or not line:
            continue
        if line.startswith("#"):
            columns = line.lstrip("#").split("\t")
            continue

        fields = line.split("\t")
        record = {
            "CHROM": fields[0],
            "POS": int(fields[1]),
            "REF": fields[3],
            "ALT": fields[4],
        }

        # Find the FORMAT field and sample column
        if len(fields) >= 10:
            fmt = fields[8].split(":")
            sample_data = fields[9].split(":")

            # Extract GT (genotype) — always the first FORMAT field
            gt_index = fmt.index("GT") if "GT" in fmt else 0
            gt_str = sample_data[gt_index]
            record["GT"] = gt_str
            record["genotype_info"] = parse_genotype(gt_str)
        else:
            record["GT"] = "./."
            record["genotype_info"] = parse_genotype("./.")

        results.append(record)
    return results


# --- Inline VCF sample ---
SAMPLE_VCF = """\
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE1
chr1	10000	.	A	G	95.0	PASS	DP=50	GT:DP	0/1:50
chr1	20000	.	C	T	88.0	PASS	DP=42	GT:DP	1/1:42
chr2	30000	.	G	A	72.0	PASS	DP=38	GT:DP	0/1:38
chr3	40000	.	T	C	60.0	PASS	DP=30	GT:DP	0/0:30
chr5	50000	.	A	G,T	85.0	PASS	DP=55	GT:DP	1/2:55
chr7	60000	.	C	T	45.0	PASS	DP=22	GT:DP	0/1:22
chr10	70000	.	G	A	90.0	PASS	DP=60	GT:DP	1/1:60
chr12	80000	.	T	C	35.0	LowQual	DP=10	GT:DP	0/1:10
chrX	90000	.	A	G	70.0	PASS	DP=40	GT:DP	1/1:40
chrX	95000	.	C	T	65.0	PASS	DP=35	GT:DP	./.:35
"""


if __name__ == "__main__":
    variants = classify_vcf_genotypes(SAMPLE_VCF)

    print("Genotype Classification of Variants:")
    print("-" * 65)
    for v in variants:
        gi = v["genotype_info"]
        print(
            f"  {v['CHROM']:6s}:{v['POS']:<8d}  {v['REF']}>{v['ALT']:5s}  "
            f"GT={v['GT']:5s}  => {gi['classification']}"
        )

    # Summary statistics
    het_count = sum(1 for v in variants if v["genotype_info"]["is_het"])
    hom_alt_count = sum(1 for v in variants if v["genotype_info"]["is_hom_alt"])
    hom_ref_count = sum(1 for v in variants if v["genotype_info"]["is_hom_ref"])
    missing_count = sum(
        1 for v in variants if v["genotype_info"]["classification"] == "missing"
    )

    print(f"\n--- Summary ---")
    print(f"  Total variants:         {len(variants)}")
    print(f"  Heterozygous (het):     {het_count}")
    print(f"  Homozygous alt (hom):   {hom_alt_count}")
    print(f"  Homozygous ref:         {hom_ref_count}")
    print(f"  Missing genotype:       {missing_count}")
    if hom_alt_count > 0:
        ratio = het_count / hom_alt_count
        print(f"  Het/Hom ratio:          {ratio:.2f}")
        print(f"  (Expected ~1.5-2.0 for WGS)")
