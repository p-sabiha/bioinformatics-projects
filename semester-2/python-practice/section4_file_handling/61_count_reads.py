"""
Problem 61: Count Reads in FASTQ Data

Biological Context:
    Knowing the total number of reads in a sequencing dataset is fundamental
    for estimating sequencing depth (coverage). For example, if you have a
    3 Gb human genome and 150 bp reads, you need ~20 million reads for 1x
    coverage. Typical whole-genome sequencing targets 30-50x coverage,
    requiring 600M-1B reads.

    Counting reads is also used to:
      - Verify that demultiplexing split the correct number of reads per sample
      - Check for data corruption (unexpected read counts)
      - Estimate sequencing cost efficiency

    Since FASTQ files can be enormous (tens of GB), efficient counting
    methods that avoid loading the entire file into memory are important.

Task:
    Count the number of reads in FASTQ data using multiple approaches:
    1. Simple parsing (load all)
    2. Line-counting (every 4th line = one read)
    3. Generator-based counting for large files
"""

import os
import tempfile


def count_reads_simple(fastq_text: str) -> int:
    """
    Count reads by parsing FASTQ text and counting '@' header lines.

    This approach validates structure but uses more memory.
    """
    lines = [l for l in fastq_text.strip().splitlines() if l.strip()]
    if len(lines) % 4 != 0:
        raise ValueError(
            f"FASTQ has {len(lines)} lines, not a multiple of 4."
        )
    return len(lines) // 4


def count_reads_by_lines(fastq_text: str) -> int:
    """
    Count reads by dividing total non-empty lines by 4.

    Fastest in-memory method -- no parsing needed.
    """
    line_count = sum(1 for line in fastq_text.strip().splitlines() if line.strip())
    return line_count // 4


def count_reads_file_generator(filepath: str) -> int:
    """
    Count reads in a FASTQ file using a memory-efficient generator.

    Reads the file line-by-line without loading it all into memory.
    Only counts lines starting with '@' that are at position 0, 4, 8, ...
    (i.e., every 4th line starting from line 0).

    Args:
        filepath: Path to the FASTQ file.

    Returns:
        Number of reads.
    """
    count = 0
    with open(filepath, "r") as f:
        for i, line in enumerate(f):
            # Every 4th line (0-indexed: 0, 4, 8, ...) should be a header
            if i % 4 == 0 and line.strip():
                count += 1
    return count


def count_reads_fast(filepath: str) -> int:
    """
    Ultra-fast read counting: just count total lines and divide by 4.

    This is the fastest method for well-formatted FASTQ files.
    It avoids even checking line content.
    """
    line_count = 0
    with open(filepath, "r") as f:
        for _ in f:
            line_count += 1
    return line_count // 4


def summarize_fastq(fastq_text: str) -> dict:
    """
    Provide a quick summary: read count, total bases, mean read length.
    """
    lines = [l for l in fastq_text.strip().splitlines() if l.strip()]
    n_reads = len(lines) // 4
    total_bases = 0
    lengths: list[int] = []

    for i in range(0, len(lines), 4):
        seq = lines[i + 1].strip()
        total_bases += len(seq)
        lengths.append(len(seq))

    return {
        "read_count": n_reads,
        "total_bases": total_bases,
        "mean_length": total_bases / n_reads if n_reads else 0,
        "min_length": min(lengths) if lengths else 0,
        "max_length": max(lengths) if lengths else 0,
    }


if __name__ == "__main__":
    # --- Sample FASTQ data ---
    sample_fastq = """\
@read_1 instrument:run:flowcell:lane:tile:x:y
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
+
IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBB
@read_2 instrument:run:flowcell:lane:tile:x:y
GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA
+
BBBBBBCCCCDDDDEEEEFFFFGGGGHHHHIIIIBBBBCCCCDD
@read_3 instrument:run:flowcell:lane:tile:x:y
CTTGAAGGCTAATTCAGTGCTCAGCATCGATCGAATCGATCGATCGATCGATCGATCGAC
+
IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAA@@
@read_4 instrument:run:flowcell:lane:tile:x:y
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
+
!!!!!!!!!#####$$$$%%%%%&&&&&'''((())***++
@read_5 instrument:run:flowcell:lane:tile:x:y
GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA
+
IIIIIIIIIHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAAIIIIIIIIIHHHHHHHHG
@read_6 instrument:run:flowcell:lane:tile:x:y
ATCGATCGATCG
+
IIIIIIIIIHHH
"""

    print("=" * 60)
    print("FASTQ Read Counter Demo")
    print("=" * 60)

    # Method 1: Simple parsing
    count1 = count_reads_simple(sample_fastq)
    print(f"\nMethod 1 (parse & validate): {count1} reads")

    # Method 2: Line counting
    count2 = count_reads_by_lines(sample_fastq)
    print(f"Method 2 (line counting):    {count2} reads")

    # Method 3 & 4: File-based counting (write to temp file first)
    tmp_dir = tempfile.mkdtemp()
    tmp_path = os.path.join(tmp_dir, "sample.fastq")
    with open(tmp_path, "w") as f:
        f.write(sample_fastq)

    count3 = count_reads_file_generator(tmp_path)
    print(f"Method 3 (file generator):   {count3} reads")

    count4 = count_reads_fast(tmp_path)
    print(f"Method 4 (fast line count):  {count4} reads")

    # Clean up temp file
    os.remove(tmp_path)
    os.rmdir(tmp_dir)

    # Summary statistics
    summary = summarize_fastq(sample_fastq)
    print(f"\n--- Dataset Summary ---")
    print(f"  Total reads  : {summary['read_count']}")
    print(f"  Total bases  : {summary['total_bases']:,}")
    print(f"  Mean length  : {summary['mean_length']:.1f} bp")
    print(f"  Min length   : {summary['min_length']} bp")
    print(f"  Max length   : {summary['max_length']} bp")

    # Coverage estimate example
    genome_size = 3_000_000_000  # human genome ~3 Gb
    print(f"\n--- Coverage Estimate (human genome = 3 Gb) ---")
    if summary["total_bases"] > 0:
        coverage = summary["total_bases"] / genome_size
        reads_for_30x = int(30 * genome_size / summary["mean_length"])
        print(f"  Coverage with this data : {coverage:.10f}x")
        print(f"  Reads needed for 30x   : {reads_for_30x:,}")
