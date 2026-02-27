"""
Problem 66: Read Compressed Files (.gz) Using gzip Module

Biological Context:
    Genomics files are almost always stored compressed to save disk space and
    transfer bandwidth. A typical FASTQ file compresses 3-5x with gzip:
      - Uncompressed: 50 GB  ->  Compressed: 10-15 GB

    The convention is:
      - .fastq.gz  (compressed FASTQ)
      - .fasta.gz  (compressed FASTA)
      - .vcf.gz    (compressed VCF, often bgzipped for indexing)
      - .bed.gz    (compressed BED)

    Most bioinformatics tools (BWA, STAR, samtools) accept .gz files directly.
    Python's built-in `gzip` module lets you read/write .gz files transparently
    without manually decompressing them.

Task:
    Demonstrate reading and writing gzip-compressed bioinformatics files
    using Python's gzip module. Compare compressed vs. uncompressed sizes.
"""

import gzip
import os
import tempfile


def write_gzipped(filepath: str, content: str) -> int:
    """
    Write text content to a gzip-compressed file.

    Args:
        filepath: Output path (should end with .gz).
        content: Text content to compress and write.

    Returns:
        Size of the compressed file in bytes.
    """
    with gzip.open(filepath, "wt", encoding="utf-8") as f:
        f.write(content)
    return os.path.getsize(filepath)


def read_gzipped(filepath: str) -> str:
    """
    Read and decompress a gzip file, returning its text content.

    Args:
        filepath: Path to a .gz file.

    Returns:
        Decompressed text content.
    """
    with gzip.open(filepath, "rt", encoding="utf-8") as f:
        return f.read()


def read_gzipped_lines(filepath: str):
    """
    Generator that yields decompressed lines one at a time.

    Memory efficient for large compressed files.
    """
    with gzip.open(filepath, "rt", encoding="utf-8") as f:
        for line in f:
            yield line.rstrip("\n")


def parse_fasta_gz(filepath: str) -> list[tuple[str, str]]:
    """
    Parse a gzip-compressed FASTA file.

    Works identically to a regular FASTA parser, but reads from .gz.
    """
    records: list[tuple[str, str]] = []
    current_header: str | None = None
    current_seq: list[str] = []

    for line in read_gzipped_lines(filepath):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header is not None:
                records.append((current_header, "".join(current_seq)))
            current_header = line[1:].strip()
            current_seq = []
        else:
            current_seq.append(line)

    if current_header is not None:
        records.append((current_header, "".join(current_seq)))

    return records


def count_fastq_reads_gz(filepath: str) -> int:
    """Count reads in a gzip-compressed FASTQ file (streaming)."""
    count = 0
    for i, _ in enumerate(read_gzipped_lines(filepath)):
        if i % 4 == 0:
            count += 1
    return count


if __name__ == "__main__":
    print("=" * 60)
    print("Compressed File Reading Demo (gzip)")
    print("=" * 60)

    tmp_dir = tempfile.mkdtemp()

    # --- Demo 1: Compress and read a FASTA file ---
    sample_fasta = """\
>BRCA1 Homo sapiens BRCA1 DNA repair gene
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
ATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGAC
CACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAG
TGTCCTTTATGTAAGAATGATATAACCAAAAGGAGCCTACAAGAAAGTACGAGATTTAGT
CAACTTGTTGAAGAGCTATTGAAAATCATTTGTGCTTTTCAGCTTGACACAGGTTTGGAG
>TP53 Homo sapiens tumor protein p53
ATGGAGGAGCCGCAGTCAGATCCTAGCGTGAGTTTGCACTGAGGGCCACTGCCTGCCTC
CCAGCTACTCGGGAGTCGATGCTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTC
CCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGACATTCTCCACT
>EGFR Epidermal growth factor receptor
ATGCGACCCTCCGGGACGGCCGGGGCAGCGCTCCTGGCGCTGCTGGCTGCGCTCTGCCC
CGGCGAGTCGGGCTCTGGAGGAAAAGAAAGTTTGCCAAGGCACGAGTAACAAGCTCACGC
AGTTGGGCACTTTTGAAGATCATTTTCTCAGCCTCCAGAGGATGTTCAATAACTGTGAGG
"""

    # Write uncompressed
    fasta_path = os.path.join(tmp_dir, "sequences.fasta")
    with open(fasta_path, "w") as f:
        f.write(sample_fasta)
    uncompressed_size = os.path.getsize(fasta_path)

    # Write compressed
    fasta_gz_path = os.path.join(tmp_dir, "sequences.fasta.gz")
    compressed_size = write_gzipped(fasta_gz_path, sample_fasta)

    ratio = uncompressed_size / compressed_size if compressed_size else 0
    print(f"\n--- FASTA Compression ---")
    print(f"  Uncompressed : {uncompressed_size:,} bytes")
    print(f"  Compressed   : {compressed_size:,} bytes")
    print(f"  Ratio        : {ratio:.1f}x")

    # Read back compressed FASTA
    records = parse_fasta_gz(fasta_gz_path)
    print(f"\n  Parsed {len(records)} records from .fasta.gz:")
    for header, seq in records:
        print(f"    {header[:40]:40s} length={len(seq)} bp")

    # --- Demo 2: Compress and read a FASTQ file ---
    print(f"\n--- FASTQ Compression ---")

    sample_fastq = ""
    import random
    random.seed(42)
    bases = "ATCG"
    for i in range(500):
        read_len = random.randint(75, 150)
        seq = "".join(random.choice(bases) for _ in range(read_len))
        qual = "".join(chr(random.randint(33, 73)) for _ in range(read_len))
        sample_fastq += f"@read_{i+1} simulated\n{seq}\n+\n{qual}\n"

    fastq_path = os.path.join(tmp_dir, "reads.fastq")
    fastq_gz_path = os.path.join(tmp_dir, "reads.fastq.gz")

    with open(fastq_path, "w") as f:
        f.write(sample_fastq)
    uncompressed_fq = os.path.getsize(fastq_path)

    compressed_fq = write_gzipped(fastq_gz_path, sample_fastq)
    ratio_fq = uncompressed_fq / compressed_fq if compressed_fq else 0

    print(f"  Uncompressed : {uncompressed_fq:,} bytes")
    print(f"  Compressed   : {compressed_fq:,} bytes")
    print(f"  Ratio        : {ratio_fq:.1f}x")

    # Count reads from compressed file
    read_count = count_fastq_reads_gz(fastq_gz_path)
    print(f"  Reads counted from .fastq.gz: {read_count}")

    # --- Demo 3: Line-by-line streaming from .gz ---
    print(f"\n--- Streaming from .gz (first 5 lines) ---")
    for i, line in enumerate(read_gzipped_lines(fasta_gz_path)):
        if i >= 5:
            print("  ...")
            break
        print(f"  {line[:70]}")

    # --- Demo 4: Verify round-trip integrity ---
    print(f"\n--- Round-trip Integrity Check ---")
    decompressed = read_gzipped(fasta_gz_path)
    match = decompressed == sample_fasta
    print(f"  Original == Decompressed: {match}")

    # Clean up
    for f in [fasta_path, fasta_gz_path, fastq_path, fastq_gz_path]:
        if os.path.exists(f):
            os.remove(f)
    os.rmdir(tmp_dir)
    print("\nTemporary files cleaned up.")
