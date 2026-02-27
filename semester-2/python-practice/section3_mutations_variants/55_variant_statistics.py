"""
Problem 55: Summarize Variant Statistics (Counts, Types, Distribution)

Biological Context:
    After variant calling and filtering, a comprehensive statistical summary
    helps assess data quality and biological characteristics:

    - Total variant count and breakdown by type (SNP, InDel, MNP)
    - Ti/Tv ratio (expected ~2.0 for WGS, ~2.8 for exome)
    - Het/Hom ratio (expected ~1.5-2.0 for WGS)
    - Variant distribution across chromosomes
    - FILTER status breakdown (PASS vs filtered)
    - Variant density (variants per megabase)

    These statistics are a standard part of any variant calling QC report
    and are checked before proceeding with downstream analysis.

Task:
    Parse VCF data and produce a comprehensive statistical summary.
"""

import re


def classify_variant_type(ref: str, alt: str) -> str:
    """
    Classify a variant as SNP, insertion, deletion, or MNP.

    Args:
        ref: Reference allele.
        alt: Alternate allele (single allele, no commas).

    Returns:
        One of 'SNP', 'INS', 'DEL', 'MNP', or 'COMPLEX'.
    """
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    elif len(ref) == 1 and len(alt) > 1:
        return "INS"
    elif len(ref) > 1 and len(alt) == 1:
        return "DEL"
    elif len(ref) == len(alt) and len(ref) > 1:
        return "MNP"
    else:
        return "COMPLEX"


def is_transition(ref: str, alt: str) -> bool | None:
    """Check if a SNP is a transition (returns None for non-SNPs)."""
    if len(ref) != 1 or len(alt) != 1:
        return None
    purines = {"A", "G"}
    pyrimidines = {"C", "T"}
    return ((ref in purines and alt in purines) or
            (ref in pyrimidines and alt in pyrimidines))


def parse_genotype(gt_str: str) -> str:
    """Classify genotype as het, hom_alt, hom_ref, or missing."""
    parts = re.split(r'[/|]', gt_str)
    if "." in parts:
        return "missing"
    alleles = [int(a) for a in parts]
    if alleles[0] == alleles[1]:
        return "hom_ref" if alleles[0] == 0 else "hom_alt"
    return "het"


def compute_variant_statistics(vcf_text: str) -> dict:
    """
    Compute comprehensive statistics from VCF data.

    Args:
        vcf_text: Raw VCF content as a string.

    Returns:
        Dict with statistical summary fields.
    """
    stats = {
        "total_variants": 0,
        "variant_types": {},     # SNP, INS, DEL, MNP, COMPLEX
        "filter_status": {},     # PASS, LowQual, etc.
        "chrom_counts": {},      # per-chromosome counts
        "ti_count": 0,
        "tv_count": 0,
        "het_count": 0,
        "hom_alt_count": 0,
        "hom_ref_count": 0,
        "missing_gt_count": 0,
        "multi_allelic": 0,
        "qual_values": [],
        "dp_values": [],
    }

    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if line.startswith("#") or not line:
            continue

        fields = line.split("\t")
        if len(fields) < 8:
            continue

        stats["total_variants"] += 1

        chrom = fields[0]
        ref = fields[3]
        alt_str = fields[4]
        qual_str = fields[5]
        filt = fields[6]
        info = fields[7]

        # Chromosome distribution
        stats["chrom_counts"][chrom] = stats["chrom_counts"].get(chrom, 0) + 1

        # Filter status
        stats["filter_status"][filt] = stats["filter_status"].get(filt, 0) + 1

        # QUAL
        if qual_str != ".":
            try:
                stats["qual_values"].append(float(qual_str))
            except ValueError:
                pass

        # DP from INFO
        for entry in info.split(";"):
            if entry.startswith("DP="):
                try:
                    stats["dp_values"].append(int(entry.split("=")[1]))
                except ValueError:
                    pass
                break

        # Handle multi-allelic sites
        alts = alt_str.split(",")
        if len(alts) > 1:
            stats["multi_allelic"] += 1

        # Classify each ALT allele
        for alt in alts:
            vtype = classify_variant_type(ref, alt)
            stats["variant_types"][vtype] = stats["variant_types"].get(vtype, 0) + 1

            # Ti/Tv (only for SNPs)
            if vtype == "SNP":
                ti = is_transition(ref, alt)
                if ti is True:
                    stats["ti_count"] += 1
                elif ti is False:
                    stats["tv_count"] += 1

        # Genotype (from first sample if present)
        if len(fields) >= 10:
            fmt = fields[8].split(":")
            sample = fields[9].split(":")
            if "GT" in fmt:
                gt_idx = fmt.index("GT")
                if gt_idx < len(sample):
                    gt_class = parse_genotype(sample[gt_idx])
                    if gt_class == "het":
                        stats["het_count"] += 1
                    elif gt_class == "hom_alt":
                        stats["hom_alt_count"] += 1
                    elif gt_class == "hom_ref":
                        stats["hom_ref_count"] += 1
                    else:
                        stats["missing_gt_count"] += 1

    return stats


def print_statistics(stats: dict) -> None:
    """Print a formatted variant statistics report."""
    print("=" * 60)
    print("        VARIANT STATISTICS SUMMARY REPORT")
    print("=" * 60)

    # Total counts
    print(f"\n  Total variant records:  {stats['total_variants']}")
    print(f"  Multi-allelic sites:   {stats['multi_allelic']}")

    # Variant types
    print(f"\n  --- Variant Types ---")
    for vtype in ["SNP", "INS", "DEL", "MNP", "COMPLEX"]:
        count = stats["variant_types"].get(vtype, 0)
        if count > 0:
            pct = 100 * count / sum(stats["variant_types"].values())
            bar = "#" * int(pct / 3)
            print(f"    {vtype:8s}  {count:5d}  ({pct:5.1f}%)  {bar}")

    # Ti/Tv ratio
    print(f"\n  --- Transition/Transversion ---")
    print(f"    Transitions (Ti):   {stats['ti_count']}")
    print(f"    Transversions (Tv): {stats['tv_count']}")
    if stats["tv_count"] > 0:
        ratio = stats["ti_count"] / stats["tv_count"]
        print(f"    Ti/Tv ratio:        {ratio:.2f}")
    else:
        print(f"    Ti/Tv ratio:        N/A (no transversions)")

    # Genotype stats
    total_gt = (stats["het_count"] + stats["hom_alt_count"] +
                stats["hom_ref_count"] + stats["missing_gt_count"])
    if total_gt > 0:
        print(f"\n  --- Genotype Distribution ---")
        print(f"    Heterozygous:       {stats['het_count']}")
        print(f"    Homozygous ALT:     {stats['hom_alt_count']}")
        print(f"    Homozygous REF:     {stats['hom_ref_count']}")
        print(f"    Missing:            {stats['missing_gt_count']}")
        if stats["hom_alt_count"] > 0:
            het_hom = stats["het_count"] / stats["hom_alt_count"]
            print(f"    Het/Hom ratio:      {het_hom:.2f}")

    # Filter status
    print(f"\n  --- Filter Status ---")
    for filt, count in sorted(stats["filter_status"].items()):
        pct = 100 * count / stats["total_variants"]
        print(f"    {filt:12s}  {count:5d}  ({pct:5.1f}%)")

    # Chromosome distribution
    print(f"\n  --- Chromosome Distribution ---")
    for chrom in sorted(stats["chrom_counts"].keys(),
                        key=lambda c: (0, int(c.replace("chr", "")))
                        if c.replace("chr", "").isdigit()
                        else (1, 0)):
        count = stats["chrom_counts"][chrom]
        bar = "#" * count
        print(f"    {chrom:6s}  {count:3d}  {bar}")

    # Quality statistics
    if stats["qual_values"]:
        quals = stats["qual_values"]
        print(f"\n  --- Quality Score Summary ---")
        print(f"    Min QUAL:    {min(quals):.1f}")
        print(f"    Max QUAL:    {max(quals):.1f}")
        print(f"    Mean QUAL:   {sum(quals)/len(quals):.1f}")
        sorted_q = sorted(quals)
        median = sorted_q[len(sorted_q) // 2]
        print(f"    Median QUAL: {median:.1f}")

    # Depth statistics
    if stats["dp_values"]:
        dps = stats["dp_values"]
        print(f"\n  --- Read Depth Summary ---")
        print(f"    Min DP:      {min(dps)}")
        print(f"    Max DP:      {max(dps)}")
        print(f"    Mean DP:     {sum(dps)/len(dps):.1f}")

    print("\n" + "=" * 60)


# --- Inline sample VCF (larger dataset for meaningful statistics) ---
SAMPLE_VCF = """\
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE1
chr1	10000	rs100	A	G	95.0	PASS	DP=50;AF=0.45	GT:DP	0/1:50
chr1	20000	rs101	C	T	88.0	PASS	DP=42;AF=0.50	GT:DP	1/1:42
chr1	35000	.	G	A	15.0	LowQual	DP=6;AF=0.10	GT:DP	0/1:6
chr1	48000	rs102	T	C	72.0	PASS	DP=38;AF=0.48	GT:DP	0/1:38
chr2	12000	rs200	A	G	60.0	PASS	DP=30;AF=0.30	GT:DP	0/1:30
chr2	25000	.	C	A	22.0	LowQual	DP=8;AF=0.12	GT:DP	0/1:8
chr2	45000	rs201	G	T	85.0	PASS	DP=55;AF=0.42	GT:DP	0/1:55
chr3	15000	rs300	A	C	78.0	PASS	DP=44;AF=0.38	GT:DP	0/1:44
chr3	30000	rs301	T	G	65.0	PASS	DP=35;AF=0.35	GT:DP	1/1:35
chr5	20000	.	AT	A	55.0	PASS	DP=28;AF=0.25	GT:DP	0/1:28
chr5	40000	rs500	C	T	92.0	PASS	DP=60;AF=0.50	GT:DP	1/1:60
chr5	55000	rs501	A	G	45.0	PASS	DP=22;AF=0.28	GT:DP	0/1:22
chr7	18000	rs700	G	A	80.0	PASS	DP=48;AF=0.45	GT:DP	0/1:48
chr7	35000	.	A	ATCG	40.0	PASS	DP=20;AF=0.20	GT:DP	0/1:20
chr10	22000	rs1000	C	G	70.0	PASS	DP=40;AF=0.40	GT:DP	0/1:40
chr10	45000	rs1001	G	T,A	75.0	PASS	DP=36;AF=0.25,0.15	GT:DP	1/2:36
chr12	10000	rs1200	T	C	58.0	PASS	DP=32;AF=0.32	GT:DP	0/1:32
chr15	25000	.	A	G	10.0	LowQual	DP=4;AF=0.08	GT:DP	0/1:4
chrX	30000	rs2000	C	T	82.0	PASS	DP=45;AF=0.50	GT:DP	1/1:45
chrX	50000	rs2001	G	C	68.0	PASS	DP=38;AF=0.42	GT:DP	0/1:38
"""


if __name__ == "__main__":
    stats = compute_variant_statistics(SAMPLE_VCF)
    print_statistics(stats)
