"""
Problem 62: Parse GFF/GTF File Format

Biological Context:
    GFF (General Feature Format) and GTF (Gene Transfer Format) are
    tab-separated formats used to describe genomic features — genes, exons,
    CDS, regulatory regions, etc. They are produced by genome annotation
    pipelines (e.g., GENCODE, Ensembl, NCBI RefSeq) and are essential for:
      - Knowing where genes are located on chromosomes
      - Defining exon-intron boundaries
      - Annotating variants relative to gene structures

    GFF3 has 9 tab-separated columns:
      1. seqid     - Chromosome or scaffold name
      2. source    - Annotation source (e.g., "ensembl", "havana")
      3. type      - Feature type (gene, mRNA, exon, CDS, etc.)
      4. start     - Start position (1-based, inclusive)
      5. end       - End position (1-based, inclusive)
      6. score     - A floating point score or '.'
      7. strand    - '+' (forward), '-' (reverse), or '.'
      8. phase     - Reading frame for CDS (0, 1, 2) or '.'
      9. attributes - Semicolon-separated key=value pairs

Task:
    Parse GFF-formatted text into structured records. Handle comments,
    blank lines, and the attribute column.
"""


def parse_attributes(attr_string: str) -> dict[str, str]:
    """
    Parse the GFF3 attributes column (column 9) into a dictionary.

    GFF3 format:  key1=value1;key2=value2
    GTF format:   key1 "value1"; key2 "value2"

    This function handles both formats.
    """
    attributes: dict[str, str] = {}
    if not attr_string or attr_string == ".":
        return attributes

    for item in attr_string.strip().rstrip(";").split(";"):
        item = item.strip()
        if not item:
            continue

        if "=" in item:
            # GFF3 format: key=value
            key, _, value = item.partition("=")
            attributes[key.strip()] = value.strip()
        elif " " in item:
            # GTF format: key "value"
            key, _, value = item.partition(" ")
            attributes[key.strip()] = value.strip().strip('"')

    return attributes


def parse_gff(gff_text: str) -> list[dict]:
    """
    Parse GFF/GTF formatted text into a list of feature dictionaries.

    Args:
        gff_text: String containing GFF/GTF lines.

    Returns:
        List of dicts with keys: seqid, source, type, start, end,
        score, strand, phase, attributes.
    """
    features: list[dict] = []

    for line in gff_text.strip().splitlines():
        line = line.strip()

        # Skip comments and blank lines
        if not line or line.startswith("#"):
            continue

        fields = line.split("\t")
        if len(fields) < 9:
            continue  # skip malformed lines

        feature = {
            "seqid": fields[0],
            "source": fields[1],
            "type": fields[2],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "score": fields[5] if fields[5] == "." else float(fields[5]),
            "strand": fields[6],
            "phase": fields[7] if fields[7] == "." else int(fields[7]),
            "attributes": parse_attributes(fields[8]),
        }
        features.append(feature)

    return features


def filter_by_type(features: list[dict], feature_type: str) -> list[dict]:
    """Return only features matching the given type (e.g., 'gene', 'exon')."""
    return [f for f in features if f["type"] == feature_type]


def filter_by_chromosome(features: list[dict], chrom: str) -> list[dict]:
    """Return only features on the specified chromosome."""
    return [f for f in features if f["seqid"] == chrom]


if __name__ == "__main__":
    # --- Sample GFF3 data (resembling GENCODE human annotation) ---
    sample_gff = """\
##gff-version 3
##sequence-region chr1 1 248956422
##species https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9606
chr1\tensembl\tgene\t11869\t14409\t.\t+\t.\tID=ENSG00000223972;Name=DDX11L1;biotype=transcribed_unprocessed_pseudogene
chr1\tensembl\ttranscript\t11869\t14409\t.\t+\t.\tID=ENST00000456328;Parent=ENSG00000223972;Name=DDX11L1-202
chr1\tensembl\texon\t11869\t12227\t.\t+\t.\tID=exon1;Parent=ENST00000456328
chr1\tensembl\texon\t12613\t12721\t.\t+\t.\tID=exon2;Parent=ENST00000456328
chr1\tensembl\texon\t13221\t14409\t.\t+\t.\tID=exon3;Parent=ENST00000456328
chr1\thavana\tgene\t14404\t29570\t.\t-\t.\tID=ENSG00000227232;Name=WASH7P;biotype=unprocessed_pseudogene
chr1\thavana\ttranscript\t14404\t29570\t.\t-\t.\tID=ENST00000488147;Parent=ENSG00000227232;Name=WASH7P-201
chr1\thavana\texon\t14404\t14501\t.\t-\t.\tID=exon4;Parent=ENST00000488147
chr1\thavana\texon\t15005\t15038\t.\t-\t.\tID=exon5;Parent=ENST00000488147
chr1\thavana\texon\t24738\t24891\t.\t-\t.\tID=exon6;Parent=ENST00000488147
chr1\thavana\texon\t29534\t29570\t.\t-\t.\tID=exon7;Parent=ENST00000488147
chr7\tensembl\tgene\t55019021\t55211628\t.\t+\t.\tID=ENSG00000146648;Name=EGFR;biotype=protein_coding
chr7\tensembl\tCDS\t55019278\t55019365\t.\t+\t0\tID=CDS1;Parent=ENST00000275493;Name=EGFR-CDS
chr17\tensembl\tgene\t43044295\t43170245\t.\t-\t.\tID=ENSG00000012048;Name=BRCA1;biotype=protein_coding
chr17\tensembl\tCDS\t43044295\t43045802\t.\t-\t0\tID=CDS2;Parent=ENST00000357654;Name=BRCA1-CDS
"""

    print("=" * 60)
    print("GFF/GTF Parser Demo")
    print("=" * 60)

    features = parse_gff(sample_gff)
    print(f"\nTotal features parsed: {len(features)}")

    # Show all features
    print("\n--- All Features ---")
    for f in features:
        attrs_str = "; ".join(f"{k}={v}" for k, v in f["attributes"].items())
        print(
            f"  {f['seqid']:5s} {f['type']:12s} {f['start']:>12,}-{f['end']:>12,} "
            f"{f['strand']} [{attrs_str}]"
        )

    # Filter by type
    genes = filter_by_type(features, "gene")
    print(f"\n--- Genes only ({len(genes)}) ---")
    for g in genes:
        name = g["attributes"].get("Name", "unknown")
        biotype = g["attributes"].get("biotype", "unknown")
        length = g["end"] - g["start"] + 1
        print(
            f"  {name:10s} ({biotype:30s}) "
            f"{g['seqid']}:{g['start']:,}-{g['end']:,} ({g['strand']}) "
            f"length={length:,} bp"
        )

    # Filter by chromosome
    chr1_features = filter_by_chromosome(features, "chr1")
    print(f"\n--- chr1 features ({len(chr1_features)}) ---")
    for f in chr1_features:
        name = f["attributes"].get("Name", f["attributes"].get("ID", "?"))
        print(f"  {f['type']:12s} {name:20s} {f['start']:>12,}-{f['end']:>12,}")

    # Exon counts
    exons = filter_by_type(features, "exon")
    print(f"\n--- Exons ({len(exons)}) ---")
    for e in exons:
        parent = e["attributes"].get("Parent", "?")
        length = e["end"] - e["start"] + 1
        print(f"  {e['attributes'].get('ID', '?'):8s} parent={parent:25s} length={length} bp")
