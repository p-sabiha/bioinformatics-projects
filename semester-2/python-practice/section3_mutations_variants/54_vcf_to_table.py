"""
Problem 54: Convert VCF Data to a Tabular Format

Biological Context:
    VCF files, while being the standard format for variant data, are not
    easy to analyze directly. Researchers often need to convert VCF data
    into flat tabular formats (TSV/CSV) for:
      - Loading into spreadsheets (Excel, Google Sheets)
      - Statistical analysis in R or pandas
      - Sharing with collaborators who don't use bioinformatics tools
      - Quick manual review of variants

    This conversion involves parsing the INFO and FORMAT/SAMPLE fields into
    individual columns, making the data "tidy" (one observation per row,
    one variable per column).

Task:
    Parse a VCF string and convert it into a clean tab-separated table with
    expanded INFO and genotype fields.
"""

import csv
import io


def parse_info(info_str: str) -> dict[str, str]:
    """Parse VCF INFO field into a dict."""
    if info_str == "." or not info_str:
        return {}
    result = {}
    for entry in info_str.split(";"):
        if "=" in entry:
            key, value = entry.split("=", 1)
            result[key] = value
        else:
            result[entry] = "True"
    return result


def parse_sample_field(fmt_str: str, sample_str: str) -> dict[str, str]:
    """Parse VCF FORMAT and sample fields into a dict."""
    fmt_keys = fmt_str.split(":")
    sample_vals = sample_str.split(":")
    result = {}
    for i, key in enumerate(fmt_keys):
        if i < len(sample_vals):
            result[key] = sample_vals[i]
    return result


def vcf_to_table(
    vcf_text: str,
    info_fields: list[str] | None = None,
    sample_fields: list[str] | None = None,
) -> list[dict]:
    """
    Convert VCF text to a list of flat dicts (tabular rows).

    Args:
        vcf_text: Raw VCF content.
        info_fields: Specific INFO fields to extract (None = extract all found).
        sample_fields: Specific FORMAT/sample fields to extract.

    Returns:
        List of dicts, each representing one row in the output table.
    """
    rows = []
    sample_names = []

    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if line.startswith("##") or not line:
            continue

        if line.startswith("#"):
            cols = line.lstrip("#").split("\t")
            if len(cols) > 9:
                sample_names = cols[9:]
            continue

        fields = line.split("\t")
        if len(fields) < 8:
            continue

        # Base columns
        row = {
            "CHROM": fields[0],
            "POS": fields[1],
            "ID": fields[2],
            "REF": fields[3],
            "ALT": fields[4],
            "QUAL": fields[5],
            "FILTER": fields[6],
        }

        # Parse and expand INFO
        info_dict = parse_info(fields[7])
        if info_fields:
            for key in info_fields:
                row[f"INFO_{key}"] = info_dict.get(key, ".")
        else:
            for key, value in info_dict.items():
                row[f"INFO_{key}"] = value

        # Parse sample columns (if present)
        if len(fields) >= 10:
            fmt_str = fields[8]
            for i, sample_data in enumerate(fields[9:]):
                sample_name = sample_names[i] if i < len(sample_names) else f"SAMPLE{i+1}"
                sample_dict = parse_sample_field(fmt_str, sample_data)
                if sample_fields:
                    for key in sample_fields:
                        row[f"{sample_name}_{key}"] = sample_dict.get(key, ".")
                else:
                    for key, value in sample_dict.items():
                        row[f"{sample_name}_{key}"] = value

        rows.append(row)

    return rows


def table_to_tsv(rows: list[dict]) -> str:
    """
    Convert a list of row dicts to a TSV string.

    Args:
        rows: List of dicts (from vcf_to_table).

    Returns:
        TSV-formatted string.
    """
    if not rows:
        return ""

    # Collect all unique column names in order
    all_columns: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen:
                all_columns.append(key)
                seen.add(key)

    output = io.StringIO()
    writer = csv.writer(output, delimiter="\t")
    writer.writerow(all_columns)
    for row in rows:
        writer.writerow([row.get(col, ".") for col in all_columns])

    return output.getvalue()


# --- Inline sample VCF ---
SAMPLE_VCF = """\
##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping Quality">
##INFO=<ID=Gene,Number=1,Type=String,Description="Gene Name">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE1	SAMPLE2
chr1	10000	rs100	A	G	95.0	PASS	DP=50;AF=0.45;MQ=60;Gene=BRCA1	GT:DP:GQ	0/1:25:99	0/0:25:95
chr1	20000	rs200	C	T	40.0	PASS	DP=30;AF=0.30;MQ=55;Gene=TP53	GT:DP:GQ	0/1:18:85	0/1:12:70
chr2	30000	.	G	A	12.0	LowQual	DP=8;AF=0.12;MQ=30;Gene=EGFR	GT:DP:GQ	0/1:5:25	0/0:3:15
chr3	40000	rs300	T	C	88.0	PASS	DP=65;AF=0.50;MQ=60;Gene=KRAS	GT:DP:GQ	1/1:30:99	0/1:35:90
chr5	50000	rs400	A	T	72.0	PASS	DP=42;AF=0.38;MQ=58;Gene=BRAF	GT:DP:GQ	0/1:20:88	0/0:22:92
"""


if __name__ == "__main__":
    print("=== VCF to Table Conversion ===\n")

    # Convert with all fields
    rows = vcf_to_table(SAMPLE_VCF)
    tsv_output = table_to_tsv(rows)

    print("Full TSV output:")
    print("-" * 100)
    print(tsv_output)

    # Convert with selected fields only
    print("\n=== Selective extraction (specific INFO + sample fields) ===\n")
    rows_selective = vcf_to_table(
        SAMPLE_VCF,
        info_fields=["Gene", "AF", "DP"],
        sample_fields=["GT", "DP"],
    )
    tsv_selective = table_to_tsv(rows_selective)
    print(tsv_selective)

    # Show as a formatted table
    print("\n=== Formatted view ===\n")
    if rows:
        cols = list(rows[0].keys())
        # Print header
        header = "  ".join(f"{c:>12s}" for c in cols[:8])  # first 8 columns
        print(header)
        print("-" * len(header))
        for row in rows:
            values = "  ".join(f"{str(row.get(c, '.')):>12s}" for c in cols[:8])
            print(values)
