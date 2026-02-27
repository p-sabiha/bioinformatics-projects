"""
Problem 42: Parse a VCF File

Biological Context:
    VCF (Variant Call Format) is the standard file format for storing genetic
    variants discovered by sequencing. It is used by all major variant calling
    tools (GATK, bcftools, DeepVariant, etc.).

    VCF structure:
      - Header lines start with '##' (metadata) or '#' (column names)
      - Data lines have 8 mandatory columns:
        CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO
      - Optional columns: FORMAT, followed by sample genotype columns

    Learning to parse VCF is essential for any bioinformatics work.

Task:
    Parse a VCF string (inline sample) into structured records.
"""


# A realistic but simplified sample VCF
SAMPLE_VCF = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE1
chr1	12345	rs001	A	G	99.0	PASS	DP=45;AF=0.5;MQ=60.0	GT:DP	0/1:45
chr1	23456	rs002	C	T	35.2	PASS	DP=30;AF=0.3;MQ=55.0	GT:DP	0/1:30
chr2	34567	.	G	A	15.0	LowQual	DP=8;AF=0.12;MQ=30.0	GT:DP	0/1:8
chr3	45678	rs003	T	C	82.5	PASS	DP=52;AF=0.48;MQ=59.0	GT:DP	1/1:52
chr5	56789	rs004	A	T	50.0	PASS	DP=25;AF=0.4;MQ=58.0	GT:DP	0/1:25
chr7	67890	.	CC	C	45.0	PASS	DP=35;AF=0.35;MQ=57.0	GT:DP	0/1:35
chr10	78901	rs005	G	T,A	72.0	PASS	DP=40;AF=0.25,0.15;MQ=60.0	GT:DP	1/2:40
"""


def parse_vcf(vcf_text: str) -> dict:
    """
    Parse VCF text into structured data.

    Args:
        vcf_text: A string containing VCF content.

    Returns:
        A dict with keys:
            - 'metadata': list of metadata header lines (##...)
            - 'columns': list of column names from the #CHROM line
            - 'records': list of dicts, one per variant record
    """
    metadata = []
    columns = []
    records = []

    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if not line:
            continue

        # Metadata header lines
        if line.startswith("##"):
            metadata.append(line)
            continue

        # Column header line
        if line.startswith("#CHROM") or line.startswith("#"):
            columns = line.lstrip("#").split("\t")
            continue

        # Data line
        fields = line.split("\t")
        record = {}
        for i, col in enumerate(columns):
            if i < len(fields):
                record[col] = fields[i]

        # Parse numeric fields
        if "POS" in record:
            record["POS"] = int(record["POS"])
        if "QUAL" in record:
            try:
                record["QUAL"] = float(record["QUAL"])
            except ValueError:
                record["QUAL"] = None  # '.' in VCF means missing

        records.append(record)

    return {
        "metadata": metadata,
        "columns": columns,
        "records": records,
    }


def print_record(rec: dict) -> None:
    """Print a single VCF record in a readable format."""
    chrom = rec.get("CHROM", "?")
    pos = rec.get("POS", "?")
    var_id = rec.get("ID", ".")
    ref = rec.get("REF", "?")
    alt = rec.get("ALT", "?")
    qual = rec.get("QUAL", "?")
    filt = rec.get("FILTER", ".")
    info = rec.get("INFO", ".")
    print(f"  {chrom}:{pos}\t{var_id}\t{ref}>{alt}\tQUAL={qual}\t"
          f"FILTER={filt}\tINFO={info}")


if __name__ == "__main__":
    parsed = parse_vcf(SAMPLE_VCF)

    print(f"Metadata lines: {len(parsed['metadata'])}")
    for m in parsed["metadata"]:
        print(f"  {m}")

    print(f"\nColumns: {parsed['columns']}")

    print(f"\nVariant records ({len(parsed['records'])}):")
    print("-" * 80)
    for rec in parsed["records"]:
        print_record(rec)

    # Quick stats
    print(f"\n--- Quick Stats ---")
    pass_count = sum(1 for r in parsed["records"] if r.get("FILTER") == "PASS")
    print(f"  Total variants:  {len(parsed['records'])}")
    print(f"  PASS variants:   {pass_count}")
    print(f"  Filtered:        {len(parsed['records']) - pass_count}")

    # Show multi-allelic sites
    multi = [r for r in parsed["records"] if "," in r.get("ALT", "")]
    if multi:
        print(f"\n  Multi-allelic sites: {len(multi)}")
        for r in multi:
            print(f"    {r['CHROM']}:{r['POS']}  ALT={r['ALT']}")
