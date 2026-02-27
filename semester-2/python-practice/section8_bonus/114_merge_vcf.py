"""
Problem 114: Merge VCF Files from Multiple Samples

When running variant calling on multiple samples independently,
you need to merge the results into a multi-sample VCF for
joint analysis. This involves:
  1. Combining variants from all samples
  2. Handling overlapping positions
  3. Maintaining per-sample genotype information
"""

from collections import defaultdict
from typing import Optional


def parse_vcf_line(line: str) -> Optional[dict]:
    """Parse a single VCF data line.

    Args:
        line: Tab-separated VCF line.

    Returns:
        Variant dict or None for header/empty lines.
    """
    line = line.strip()
    if not line or line.startswith("#"):
        return None

    fields = line.split("\t")
    if len(fields) < 8:
        return None

    info_dict = {}
    for item in fields[7].split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info_dict[k] = v

    variant = {
        "chrom": fields[0],
        "pos": int(fields[1]),
        "id": fields[2],
        "ref": fields[3],
        "alt": fields[4],
        "qual": float(fields[5]) if fields[5] != "." else 0.0,
        "filter": fields[6],
        "info": info_dict,
    }

    # Parse sample genotype if present
    if len(fields) >= 10:
        variant["format"] = fields[8]
        variant["sample_data"] = fields[9]

    return variant


def parse_vcf_data(
    vcf_lines: list[str], sample_name: str
) -> list[dict]:
    """Parse VCF lines and tag each variant with a sample name.

    Args:
        vcf_lines: Lines from a VCF file.
        sample_name: Sample identifier.

    Returns:
        List of variant dicts with sample information.
    """
    variants = []
    for line in vcf_lines:
        var = parse_vcf_line(line)
        if var:
            var["sample"] = sample_name
            variants.append(var)
    return variants


def merge_vcf_samples(
    sample_variants: dict[str, list[dict]],
) -> list[dict]:
    """Merge variants from multiple samples into a unified list.

    At each genomic position, combines information from all samples.

    Args:
        sample_variants: Dict mapping sample_name -> list of variant dicts.

    Returns:
        List of merged variant records, sorted by position.
    """
    # Index: (chrom, pos, ref, alt) -> {sample: variant_data}
    variant_index: dict[tuple, dict[str, dict]] = defaultdict(dict)

    all_samples = sorted(sample_variants.keys())

    for sample_name, variants in sample_variants.items():
        for var in variants:
            key = (var["chrom"], var["pos"], var["ref"], var["alt"])
            variant_index[key][sample_name] = var

    # Build merged records
    merged = []
    for key in sorted(variant_index.keys(), key=lambda k: (k[0], k[1])):
        chrom, pos, ref, alt = key
        sample_data = variant_index[key]

        # Combine quality scores (take max)
        quals = [sample_data[s].get("qual", 0) for s in sample_data]
        max_qual = max(quals)

        # Per-sample genotypes
        genotypes = {}
        for sample in all_samples:
            if sample in sample_data:
                gt = sample_data[sample].get("sample_data", "0/1")
                genotypes[sample] = gt
            else:
                genotypes[sample] = "./."  # Missing

        # Count how many samples have this variant
        called_in = sum(1 for s, gt in genotypes.items() if gt not in ("./.", "0/0"))

        merged.append({
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "qual": max_qual,
            "filter": "PASS",
            "num_samples_called": called_in,
            "total_samples": len(all_samples),
            "genotypes": genotypes,
        })

    return merged


def generate_merged_vcf(
    merged_variants: list[dict],
    sample_names: list[str],
) -> str:
    """Generate VCF-formatted output from merged variants.

    Args:
        merged_variants: Merged variant records.
        sample_names: Ordered list of sample names.

    Returns:
        VCF file content as a string.
    """
    lines = []
    lines.append("##fileformat=VCFv4.2")
    lines.append("##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with variant\">")
    lines.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")

    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for sample in sample_names:
        header += f"\t{sample}"
    lines.append(header)

    for var in merged_variants:
        info = f"NS={var['num_samples_called']}"
        data_line = (f"{var['chrom']}\t{var['pos']}\t.\t{var['ref']}\t{var['alt']}\t"
                     f"{var['qual']:.0f}\t{var['filter']}\t{info}\tGT")

        for sample in sample_names:
            gt = var["genotypes"].get(sample, "./.")
            # Extract just GT from sample data if it contains more fields
            if ":" in gt:
                gt = gt.split(":")[0]
            data_line += f"\t{gt}"

        lines.append(data_line)

    return "\n".join(lines)


def variant_concordance(
    merged_variants: list[dict],
    sample_names: list[str],
) -> dict:
    """Calculate variant concordance statistics between samples.

    Args:
        merged_variants: Merged variant records.
        sample_names: List of sample names.

    Returns:
        Concordance statistics dict.
    """
    total = len(merged_variants)
    in_all = sum(1 for v in merged_variants if v["num_samples_called"] == v["total_samples"])
    in_one = sum(1 for v in merged_variants if v["num_samples_called"] == 1)

    per_sample = {}
    for sample in sample_names:
        count = sum(
            1 for v in merged_variants
            if v["genotypes"].get(sample, "./.") not in ("./.", "0/0")
        )
        per_sample[sample] = count

    return {
        "total_unique_variants": total,
        "in_all_samples": in_all,
        "private_to_one_sample": in_one,
        "per_sample_counts": per_sample,
        "concordance_rate": in_all / total if total > 0 else 0,
    }


if __name__ == "__main__":
    # Sample VCF data from 3 different samples
    sample1_vcf = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1",
        "chr1\t100\t.\tA\tG\t99\tPASS\tDP=50;AF=0.5\tGT\t0/1",
        "chr1\t200\t.\tC\tT\t85\tPASS\tDP=40;AF=0.3\tGT\t0/1",
        "chr1\t500\t.\tG\tA\t75\tPASS\tDP=30;AF=0.45\tGT\t0/1",
        "chr2\t100\t.\tT\tC\t90\tPASS\tDP=55;AF=0.5\tGT\t1/1",
    ]

    sample2_vcf = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample2",
        "chr1\t100\t.\tA\tG\t92\tPASS\tDP=45;AF=0.48\tGT\t0/1",
        "chr1\t300\t.\tG\tT\t80\tPASS\tDP=35;AF=0.25\tGT\t0/1",
        "chr1\t500\t.\tG\tA\t88\tPASS\tDP=42;AF=0.5\tGT\t1/1",
        "chr2\t200\t.\tA\tC\t70\tPASS\tDP=28;AF=0.35\tGT\t0/1",
    ]

    sample3_vcf = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample3",
        "chr1\t100\t.\tA\tG\t95\tPASS\tDP=48;AF=1.0\tGT\t1/1",
        "chr1\t200\t.\tC\tT\t78\tPASS\tDP=32;AF=0.4\tGT\t0/1",
        "chr1\t400\t.\tT\tA\t65\tPASS\tDP=25;AF=0.2\tGT\t0/1",
        "chr2\t100\t.\tT\tC\t85\tPASS\tDP=50;AF=0.5\tGT\t0/1",
    ]

    # Parse each sample
    sample_data = {
        "Sample1": parse_vcf_data(sample1_vcf, "Sample1"),
        "Sample2": parse_vcf_data(sample2_vcf, "Sample2"),
        "Sample3": parse_vcf_data(sample3_vcf, "Sample3"),
    }

    print("=== VCF Merging ===\n")
    for sample, variants in sample_data.items():
        print(f"  {sample}: {len(variants)} variants")

    # Merge
    sample_names = ["Sample1", "Sample2", "Sample3"]
    merged = merge_vcf_samples(sample_data)
    print(f"\n  Merged: {len(merged)} unique variant sites\n")

    # Display merged results
    print("--- Merged Variant Table ---")
    header = f"{'Chrom':>6} {'Pos':>6} {'Ref':>4} {'Alt':>4} {'Qual':>5}"
    for s in sample_names:
        header += f" {s:>8}"
    print(header)
    print("-" * len(header))
    for var in merged:
        row = f"{var['chrom']:>6} {var['pos']:>6} {var['ref']:>4} {var['alt']:>4} {var['qual']:>5.0f}"
        for s in sample_names:
            gt = var["genotypes"].get(s, "./.")
            if ":" in gt:
                gt = gt.split(":")[0]
            row += f" {gt:>8}"
        print(row)

    # Concordance
    print("\n--- Concordance Statistics ---")
    conc = variant_concordance(merged, sample_names)
    print(f"  Total unique variants: {conc['total_unique_variants']}")
    print(f"  Found in all samples: {conc['in_all_samples']}")
    print(f"  Private to one sample: {conc['private_to_one_sample']}")
    print(f"  Concordance rate: {conc['concordance_rate']:.2%}")
    print("  Per-sample counts:")
    for sample, count in conc["per_sample_counts"].items():
        print(f"    {sample}: {count}")

    # Generate merged VCF
    print("\n--- Generated Merged VCF ---")
    vcf_output = generate_merged_vcf(merged, sample_names)
    for line in vcf_output.split("\n"):
        print(f"  {line}")
