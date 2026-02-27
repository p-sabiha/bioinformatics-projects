"""
Problem 44: Count Variants Per Chromosome from VCF Data

Biological Context:
    Variant distribution across chromosomes provides insight into genomic
    architecture. Some chromosomes may harbor more variants due to:
      - Higher recombination rates
      - More repetitive sequences (leading to calling artifacts)
      - Larger chromosome size (chr1 is the largest human chromosome)
      - Biological factors like selection pressure

    Counting variants per chromosome is a standard quality check in any
    whole-genome sequencing analysis.

Task:
    Parse VCF data and count the number of variants on each chromosome.
"""


def count_variants_per_chromosome(vcf_text: str) -> dict[str, int]:
    """
    Count the number of variant records per chromosome.

    Args:
        vcf_text: Raw VCF content as a string.

    Returns:
        Dict mapping chromosome name to variant count.
    """
    counts: dict[str, int] = {}
    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if line.startswith("#") or not line:
            continue
        fields = line.split("\t")
        if len(fields) < 2:
            continue
        chrom = fields[0]
        counts[chrom] = counts.get(chrom, 0) + 1
    return counts


def sort_chromosomes(chrom_counts: dict[str, int]) -> list[tuple[str, int]]:
    """
    Sort chromosome counts in a natural order (chr1, chr2, ..., chrX, chrY).

    Args:
        chrom_counts: Dict mapping chromosome names to counts.

    Returns:
        Sorted list of (chrom, count) tuples.
    """
    def chrom_sort_key(item: tuple[str, int]):
        name = item[0].replace("chr", "").replace("Chr", "")
        # Numeric chromosomes first, then X, Y, M
        if name.isdigit():
            return (0, int(name))
        order = {"X": 1, "Y": 2, "M": 3, "MT": 3}
        return (order.get(name.upper(), 4), 0)

    return sorted(chrom_counts.items(), key=chrom_sort_key)


# --- Inline sample VCF data ---
SAMPLE_VCF = """\
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	10234	rs100	A	G	95.0	PASS	DP=50;AF=0.45
chr1	20567	rs101	C	T	88.0	PASS	DP=42;AF=0.30
chr1	35890	.	G	A	45.0	PASS	DP=25;AF=0.20
chr2	12456	rs200	T	C	72.0	PASS	DP=38;AF=0.50
chr2	45678	rs201	A	G	60.0	PASS	DP=30;AF=0.35
chr3	11000	rs300	C	A	85.0	PASS	DP=55;AF=0.48
chr5	22000	.	G	T	30.0	LowQual	DP=10;AF=0.15
chr5	33000	rs500	T	A	92.0	PASS	DP=60;AF=0.42
chr5	44000	rs501	A	C	78.0	PASS	DP=44;AF=0.38
chr5	55000	rs502	C	G	65.0	PASS	DP=35;AF=0.28
chr7	15000	rs700	G	A	55.0	PASS	DP=28;AF=0.25
chr10	25000	rs1000	T	C	80.0	PASS	DP=48;AF=0.40
chr10	36000	.	A	G	20.0	LowQual	DP=8;AF=0.10
chrX	50000	rs2000	C	T	70.0	PASS	DP=32;AF=0.50
chrX	60000	rs2001	G	A	68.0	PASS	DP=30;AF=0.45
chrY	10000	rs3000	A	T	42.0	PASS	DP=18;AF=1.00
"""


if __name__ == "__main__":
    counts = count_variants_per_chromosome(SAMPLE_VCF)
    sorted_counts = sort_chromosomes(counts)

    total = sum(counts.values())
    print(f"Total variants: {total}")
    print(f"Chromosomes with variants: {len(counts)}\n")

    # Display as a bar chart
    max_count = max(counts.values()) if counts else 1
    print("Variants per chromosome:")
    print("-" * 45)
    for chrom, count in sorted_counts:
        bar = "#" * int(count / max_count * 20)
        pct = 100 * count / total
        print(f"  {chrom:6s}  {count:3d}  ({pct:5.1f}%)  {bar}")

    # Find the chromosome with most variants
    top_chrom, top_count = sorted_counts[0]
    for chrom, count in sorted_counts:
        if count > top_count:
            top_chrom, top_count = chrom, count
    print(f"\nChromosome with most variants: {top_chrom} ({top_count})")
