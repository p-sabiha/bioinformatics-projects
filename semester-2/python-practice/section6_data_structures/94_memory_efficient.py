"""
Problem 94: Memory-Efficient File Reading

Yield-based parsers for common bioinformatics file formats.
Instead of loading entire files into memory, these parsers yield
one record at a time -- essential when working with files that are
gigabytes in size (whole-genome VCFs, BAMs, large FASTA files).
"""

import os
import tempfile
from typing import Generator


def parse_fasta(filepath: str) -> Generator[tuple[str, str], None, None]:
    """Memory-efficient FASTA parser using yield.

    Reads one record at a time -- never holds the entire file in memory.

    Args:
        filepath: Path to FASTA file.

    Yields:
        (header, sequence) tuples.
    """
    header = ""
    seq_parts: list[str] = []

    with open(filepath) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header:
                    yield (header, "".join(seq_parts))
                header = line[1:].strip()
                seq_parts = []
            elif line:
                seq_parts.append(line)

    if header:
        yield (header, "".join(seq_parts))


def parse_fastq(filepath: str) -> Generator[dict[str, str], None, None]:
    """Memory-efficient FASTQ parser.

    FASTQ records are 4 lines: @header, sequence, +, quality.

    Args:
        filepath: Path to FASTQ file.

    Yields:
        Dict with keys: 'header', 'sequence', 'quality'.
    """
    with open(filepath) as f:
        while True:
            header_line = f.readline().rstrip("\n")
            if not header_line:
                break
            seq_line = f.readline().rstrip("\n")
            f.readline()  # '+' separator line
            qual_line = f.readline().rstrip("\n")

            if header_line.startswith("@"):
                yield {
                    "header": header_line[1:],
                    "sequence": seq_line,
                    "quality": qual_line,
                }


def parse_vcf(filepath: str) -> Generator[dict[str, str], None, None]:
    """Memory-efficient VCF parser (simplified).

    Skips header lines (starting with #) and yields one variant at a time.

    Args:
        filepath: Path to VCF file.

    Yields:
        Dict with keys: 'chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'info'.
    """
    with open(filepath) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#") or not line:
                continue
            fields = line.split("\t")
            if len(fields) >= 8:
                yield {
                    "chrom": fields[0],
                    "pos": fields[1],
                    "id": fields[2],
                    "ref": fields[3],
                    "alt": fields[4],
                    "qual": fields[5],
                    "filter": fields[6],
                    "info": fields[7],
                }


def parse_bed(filepath: str) -> Generator[dict[str, str], None, None]:
    """Memory-efficient BED file parser.

    Args:
        filepath: Path to BED file.

    Yields:
        Dict with keys: 'chrom', 'start', 'end', and optionally 'name', 'score', 'strand'.
    """
    with open(filepath) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#") or line.startswith("track") or not line:
                continue
            fields = line.split("\t")
            if len(fields) >= 3:
                record = {
                    "chrom": fields[0],
                    "start": fields[1],
                    "end": fields[2],
                }
                if len(fields) > 3:
                    record["name"] = fields[3]
                if len(fields) > 4:
                    record["score"] = fields[4]
                if len(fields) > 5:
                    record["strand"] = fields[5]
                yield record


def parse_gff(filepath: str) -> Generator[dict[str, str], None, None]:
    """Memory-efficient GFF/GTF parser (simplified).

    Args:
        filepath: Path to GFF file.

    Yields:
        Dict with standard GFF fields.
    """
    with open(filepath) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#") or not line:
                continue
            fields = line.split("\t")
            if len(fields) >= 9:
                yield {
                    "seqname": fields[0],
                    "source": fields[1],
                    "feature": fields[2],
                    "start": fields[3],
                    "end": fields[4],
                    "score": fields[5],
                    "strand": fields[6],
                    "frame": fields[7],
                    "attribute": fields[8],
                }


def streaming_stats(
    filepath: str, parser_func, seq_field: str = "sequence"
) -> dict[str, float]:
    """Compute summary statistics using a streaming parser.

    Never loads all records into memory.

    Args:
        filepath: Path to the data file.
        parser_func: Generator-based parser function.
        seq_field: Field name containing the sequence.

    Returns:
        Summary statistics dict.
    """
    total_records = 0
    total_bases = 0
    total_gc = 0

    for record in parser_func(filepath):
        if isinstance(record, tuple):
            seq = record[1]
        elif isinstance(record, dict):
            seq = record.get(seq_field, "")
        else:
            continue

        total_records += 1
        total_bases += len(seq)
        total_gc += sum(1 for b in seq.upper() if b in "GC")

    return {
        "records": total_records,
        "total_bases": total_bases,
        "avg_length": total_bases / total_records if total_records else 0,
        "avg_gc": total_gc / total_bases if total_bases else 0,
    }


def create_test_files(tmp_dir: str) -> dict[str, str]:
    """Create small test files for each format.

    Args:
        tmp_dir: Temporary directory for test files.

    Returns:
        Dict mapping format name to file path.
    """
    files = {}

    # FASTA
    fasta_path = os.path.join(tmp_dir, "test.fasta")
    with open(fasta_path, "w") as f:
        f.write(">seq1 Homo sapiens gene A\n")
        f.write("ATGCGATCGATCGATCGATCG\n")
        f.write("ATCGATCGATCGATCG\n")
        f.write(">seq2 Homo sapiens gene B\n")
        f.write("GCGCGCATATATATGCGCGC\n")
        f.write(">seq3 Mus musculus gene C\n")
        f.write("TTTTAAAACCCCGGGG\n")
    files["fasta"] = fasta_path

    # FASTQ
    fastq_path = os.path.join(tmp_dir, "test.fastq")
    with open(fastq_path, "w") as f:
        f.write("@read1\nATGCGATCGATCG\n+\nIIIIIIIIIIIII\n")
        f.write("@read2\nGCGCATATATGCGC\n+\nIIIIIIIIIIIIII\n")
        f.write("@read3\nTTTTAAAACCCC\n+\nIIIIIIIIIIII\n")
    files["fastq"] = fastq_path

    # VCF
    vcf_path = os.path.join(tmp_dir, "test.vcf")
    with open(vcf_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write("chr1\t12345\trs001\tA\tG\t99\tPASS\tDP=50;AF=0.3\n")
        f.write("chr1\t67890\trs002\tC\tT\t45\tPASS\tDP=30;AF=0.1\n")
        f.write("chr17\t7675088\trs003\tG\tA\t80\tPASS\tDP=40;AF=0.5\n")
    files["vcf"] = vcf_path

    # BED
    bed_path = os.path.join(tmp_dir, "test.bed")
    with open(bed_path, "w") as f:
        f.write("chr1\t100\t200\texon1\t1000\t+\n")
        f.write("chr1\t300\t400\texon2\t900\t+\n")
        f.write("chr17\t7668402\t7687550\tTP53\t500\t-\n")
    files["bed"] = bed_path

    return files


if __name__ == "__main__":
    tmp_dir = tempfile.mkdtemp()
    test_files = create_test_files(tmp_dir)

    # --- FASTA parsing ---
    print("=== Memory-Efficient FASTA Parser ===")
    for header, seq in parse_fasta(test_files["fasta"]):
        print(f"  >{header}")
        print(f"   {seq[:40]}{'...' if len(seq) > 40 else ''} (len={len(seq)})")

    # --- FASTQ parsing ---
    print("\n=== Memory-Efficient FASTQ Parser ===")
    for record in parse_fastq(test_files["fastq"]):
        print(f"  @{record['header']}")
        print(f"   seq: {record['sequence']}")
        print(f"   qual: {record['quality']}")

    # --- VCF parsing ---
    print("\n=== Memory-Efficient VCF Parser ===")
    for variant in parse_vcf(test_files["vcf"]):
        print(f"  {variant['chrom']}:{variant['pos']} {variant['ref']}>{variant['alt']} "
              f"(qual={variant['qual']}, {variant['info']})")

    # --- BED parsing ---
    print("\n=== Memory-Efficient BED Parser ===")
    for region in parse_bed(test_files["bed"]):
        print(f"  {region['chrom']}:{region['start']}-{region['end']} "
              f"{region.get('name', 'N/A')} ({region.get('strand', '.')})")

    # --- Streaming stats on FASTA ---
    print("\n=== Streaming Statistics (FASTA) ===")
    stats = streaming_stats(test_files["fasta"], parse_fasta)
    for key, val in stats.items():
        if isinstance(val, float):
            print(f"  {key}: {val:.4f}")
        else:
            print(f"  {key}: {val}")

    # Clean up
    for path in test_files.values():
        os.remove(path)
    os.rmdir(tmp_dir)
    print("\nCleaned up temporary files.")
