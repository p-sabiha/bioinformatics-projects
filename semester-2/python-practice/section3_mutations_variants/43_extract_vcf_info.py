"""
Problem 43: Extract INFO Field from VCF Records

Biological Context:
    The INFO column in a VCF file contains a semicolon-separated list of
    key=value pairs with important annotations about each variant, such as:
      - DP: Total read depth at the position
      - AF: Allele frequency
      - MQ: Mapping quality
      - AC: Allele count
      - AN: Total number of alleles

    Extracting and parsing these fields is essential for filtering and
    interpreting variants in downstream analysis.

Task:
    Parse the INFO field from VCF records into structured key-value pairs,
    and extract specific fields of interest.
"""


def parse_info_field(info_str: str) -> dict[str, str]:
    """
    Parse a VCF INFO field string into a dict of key-value pairs.

    The INFO field is semicolon-delimited. Each entry is either:
      - key=value  (e.g., DP=45)
      - flag       (e.g., DB — a boolean flag with no value)

    Args:
        info_str: The raw INFO string from a VCF record.

    Returns:
        Dict mapping keys to their string values (flags get value 'True').
    """
    if info_str == "." or not info_str:
        return {}

    info_dict = {}
    for entry in info_str.split(";"):
        if "=" in entry:
            key, value = entry.split("=", 1)
            info_dict[key] = value
        else:
            # Boolean flag (no value)
            info_dict[entry] = "True"
    return info_dict


def extract_info_value(info_dict: dict[str, str], key: str,
                       cast_type: type = str, default=None):
    """
    Extract a specific value from a parsed INFO dict with type casting.

    Args:
        info_dict: Parsed INFO dict from parse_info_field().
        key: The INFO key to extract (e.g., 'DP', 'AF').
        cast_type: Type to cast the value to (int, float, str).
        default: Default value if key is missing.

    Returns:
        The extracted value cast to cast_type, or default if missing.
    """
    raw = info_dict.get(key)
    if raw is None:
        return default
    try:
        return cast_type(raw)
    except (ValueError, TypeError):
        return default


def parse_vcf_records_with_info(vcf_text: str) -> list[dict]:
    """
    Parse VCF text and expand the INFO field into structured data.

    Args:
        vcf_text: Raw VCF content as a string.

    Returns:
        List of record dicts with an 'INFO_parsed' key containing the
        parsed INFO dict.
    """
    records = []
    for line in vcf_text.strip().split("\n"):
        line = line.strip()
        if line.startswith("#") or not line:
            continue

        fields = line.split("\t")
        if len(fields) < 8:
            continue

        record = {
            "CHROM": fields[0],
            "POS": int(fields[1]),
            "ID": fields[2],
            "REF": fields[3],
            "ALT": fields[4],
            "QUAL": float(fields[5]) if fields[5] != "." else None,
            "FILTER": fields[6],
            "INFO_raw": fields[7],
            "INFO_parsed": parse_info_field(fields[7]),
        }
        records.append(record)
    return records


# --- Inline sample VCF data ---
SAMPLE_VCF = """\
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	10000	rs100	A	G	95.0	PASS	DP=50;AF=0.45;MQ=60;DB
chr1	20000	rs200	C	T	40.0	PASS	DP=22;AF=0.30;MQ=55
chr2	30000	.	G	A	12.0	LowQual	DP=6;AF=0.10;MQ=25
chr3	40000	rs300	T	C	88.0	PASS	DP=65;AF=0.50;MQ=60;DB
chr5	50000	.	AT	A	60.0	PASS	DP=38;AF=0.35;MQ=58
chr7	60000	rs400	C	G	75.0	PASS	DP=44;AF=0.22;MQ=59;DB;SOMATIC
"""


if __name__ == "__main__":
    records = parse_vcf_records_with_info(SAMPLE_VCF)

    print(f"Parsed {len(records)} VCF records\n")

    # Show parsed INFO for each record
    for rec in records:
        print(f"{rec['CHROM']}:{rec['POS']}  {rec['REF']}>{rec['ALT']}")
        print(f"  Raw INFO:    {rec['INFO_raw']}")
        print(f"  Parsed INFO: {rec['INFO_parsed']}")

        # Extract specific fields with proper types
        dp = extract_info_value(rec["INFO_parsed"], "DP", int, default=0)
        af = extract_info_value(rec["INFO_parsed"], "AF", float, default=0.0)
        mq = extract_info_value(rec["INFO_parsed"], "MQ", float, default=0.0)
        is_db = "DB" in rec["INFO_parsed"]
        is_somatic = "SOMATIC" in rec["INFO_parsed"]

        print(f"  DP={dp}, AF={af}, MQ={mq}, dbSNP={is_db}, Somatic={is_somatic}")
        print()

    # Summary: find records with high depth
    print("--- Variants with DP >= 40 ---")
    for rec in records:
        dp = extract_info_value(rec["INFO_parsed"], "DP", int, default=0)
        if dp >= 40:
            print(f"  {rec['CHROM']}:{rec['POS']}  DP={dp}")
