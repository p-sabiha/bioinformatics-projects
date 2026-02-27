"""
Problem 70: Convert Between Bioinformatics Formats

Biological Context:
    Different tools and databases use different sequence formats:
      - FASTA: Simple sequences (BLAST, genome references, databases)
      - FASTQ: Sequences + quality scores (raw sequencing output)
      - Tabular: CSV/TSV for spreadsheets and custom analyses
      - GenBank: Annotated sequences (NCBI submissions)

    Common conversions in practice:
      - FASTQ -> FASTA: Discard quality scores for BLAST searches
      - FASTA -> Tabular: For spreadsheet analysis or database import
      - Multi-line FASTA -> Single-line FASTA: For tools requiring one-line seqs
      - Quality trimming + format conversion in one step

Task:
    Implement converters between FASTA, FASTQ, and tabular formats.
"""

import csv
import io
import os
import tempfile


# ---- Parsers ----

def parse_fasta(fasta_text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into (header, sequence) tuples."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    parts: list[str] = []

    for line in fasta_text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header = line[1:].strip()
            parts = []
        else:
            parts.append(line)

    if header is not None:
        records.append((header, "".join(parts)))

    return records


def parse_fastq(fastq_text: str) -> list[dict[str, str]]:
    """Parse FASTQ text into list of record dicts."""
    records: list[dict[str, str]] = []
    lines = [l for l in fastq_text.strip().splitlines() if l.strip()]

    for i in range(0, len(lines) - 3, 4):
        records.append({
            "id": lines[i].strip()[1:],  # remove '@'
            "sequence": lines[i + 1].strip(),
            "quality": lines[i + 3].strip(),
        })

    return records


# ---- FASTQ -> FASTA ----

def fastq_to_fasta(fastq_text: str, line_width: int = 60) -> str:
    """
    Convert FASTQ to FASTA format (discard quality scores).

    This is the most common format conversion in bioinformatics.
    Quality information is lost, but FASTA is accepted by more tools.

    Args:
        fastq_text: FASTQ-formatted string.
        line_width: Characters per sequence line (0 = no wrapping).

    Returns:
        FASTA-formatted string.
    """
    records = parse_fastq(fastq_text)
    lines: list[str] = []

    for rec in records:
        lines.append(f">{rec['id']}")
        seq = rec["sequence"]
        if line_width > 0:
            for i in range(0, len(seq), line_width):
                lines.append(seq[i:i + line_width])
        else:
            lines.append(seq)

    return "\n".join(lines) + "\n"


# ---- FASTA -> FASTQ (with dummy quality) ----

def fasta_to_fastq(
    fasta_text: str,
    default_quality: int = 40,
) -> str:
    """
    Convert FASTA to FASTQ format with a uniform quality score.

    Since FASTA has no quality info, a default Phred score is assigned.
    This is useful for tools that require FASTQ input.

    Args:
        fasta_text: FASTA-formatted string.
        default_quality: Phred+33 score to assign (default Q40 = 'I').

    Returns:
        FASTQ-formatted string.
    """
    records = parse_fasta(fasta_text)
    lines: list[str] = []
    qual_char = chr(default_quality + 33)

    for header, seq in records:
        lines.append(f"@{header}")
        lines.append(seq)
        lines.append("+")
        lines.append(qual_char * len(seq))

    return "\n".join(lines) + "\n"


# ---- FASTA -> Tabular (CSV/TSV) ----

def fasta_to_tabular(
    fasta_text: str,
    delimiter: str = "\t",
    include_stats: bool = True,
) -> str:
    """
    Convert FASTA to tabular format (TSV or CSV).

    Each row: ID, Description, Sequence, [Length, GC_content]

    Args:
        fasta_text: FASTA-formatted string.
        delimiter: Column separator ('\\t' for TSV, ',' for CSV).
        include_stats: If True, add length and GC content columns.

    Returns:
        Tabular formatted string.
    """
    records = parse_fasta(fasta_text)
    output = io.StringIO()
    writer = csv.writer(output, delimiter=delimiter)

    # Header row
    columns = ["ID", "Description", "Sequence"]
    if include_stats:
        columns.extend(["Length", "GC_Content"])
    writer.writerow(columns)

    for header, seq in records:
        parts = header.split(None, 1)
        seq_id = parts[0]
        description = parts[1] if len(parts) > 1 else ""

        row = [seq_id, description, seq]
        if include_stats:
            gc = (seq.upper().count("G") + seq.upper().count("C")) / len(seq) * 100 if seq else 0
            row.extend([len(seq), f"{gc:.1f}%"])

        writer.writerow(row)

    return output.getvalue()


# ---- Tabular -> FASTA ----

def tabular_to_fasta(
    tabular_text: str,
    delimiter: str = "\t",
    id_col: int = 0,
    seq_col: int = 2,
    desc_col: int = 1,
    line_width: int = 60,
) -> str:
    """
    Convert tabular data back to FASTA format.

    Args:
        tabular_text: TSV/CSV formatted string with headers.
        delimiter: Column separator.
        id_col: Column index for sequence ID.
        seq_col: Column index for sequence.
        desc_col: Column index for description (-1 to skip).
        line_width: FASTA sequence line width.

    Returns:
        FASTA-formatted string.
    """
    reader = csv.reader(io.StringIO(tabular_text), delimiter=delimiter)
    next(reader)  # skip header row

    lines: list[str] = []
    for row in reader:
        if len(row) <= max(id_col, seq_col):
            continue

        seq_id = row[id_col]
        seq = row[seq_col]
        desc = row[desc_col] if desc_col >= 0 and desc_col < len(row) else ""

        header = f">{seq_id} {desc}".strip()
        lines.append(header)
        if line_width > 0:
            for i in range(0, len(seq), line_width):
                lines.append(seq[i:i + line_width])
        else:
            lines.append(seq)

    return "\n".join(lines) + "\n"


# ---- Multi-line FASTA -> Single-line FASTA ----

def multiline_to_singleline_fasta(fasta_text: str) -> str:
    """
    Convert multi-line FASTA to single-line FASTA.

    Some tools (e.g., awk-based pipelines) require each sequence on one line.
    """
    records = parse_fasta(fasta_text)
    lines: list[str] = []
    for header, seq in records:
        lines.append(f">{header}")
        lines.append(seq)
    return "\n".join(lines) + "\n"


# ---- FASTQ -> Tabular (with quality stats) ----

def fastq_to_tabular(fastq_text: str, delimiter: str = "\t") -> str:
    """
    Convert FASTQ to tabular format with quality statistics.

    Columns: ID, Sequence, Quality, Length, Mean_Phred, Min_Phred, Max_Phred
    """
    records = parse_fastq(fastq_text)
    output = io.StringIO()
    writer = csv.writer(output, delimiter=delimiter)

    writer.writerow(["ID", "Sequence", "Quality", "Length",
                     "Mean_Phred", "Min_Phred", "Max_Phred"])

    for rec in records:
        scores = [ord(c) - 33 for c in rec["quality"]]
        mean_q = sum(scores) / len(scores) if scores else 0
        min_q = min(scores) if scores else 0
        max_q = max(scores) if scores else 0

        writer.writerow([
            rec["id"].split()[0],
            rec["sequence"],
            rec["quality"],
            len(rec["sequence"]),
            f"{mean_q:.1f}",
            min_q,
            max_q,
        ])

    return output.getvalue()


if __name__ == "__main__":
    print("=" * 60)
    print("Bioinformatics Format Converter Demo")
    print("=" * 60)

    # --- Sample FASTQ data ---
    sample_fastq = """\
@BRCA1_read1 simulated Illumina read
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
+
IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAA@@
@TP53_read1 simulated Illumina read
ATGGAGGAGCCGCAGTCAGATCCTAGCGTGAGTTTGCACTGAGGGCCACTGCCTGCCTC
+
BBBBBBCCCCDDDDEEEEFFFFGGGGHHHHIIIIBBBBCCCCDDDDEEEEFFFFGGGGHHH
@EGFR_read1 simulated Illumina read
ATGCGACCCTCCGGGACGGCCGGGGCAGCGCTCCTGGCGCTGCTGGCTGCGCTCTGCCC
+
!!!###$$$%%%&&&'''((()))***+++,,,---...///000111222333444555666
"""

    # --- Sample multi-line FASTA ---
    sample_fasta = """\
>INSULIN Human insulin preprotein
MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT
RREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENY
CN
>HEMOGLOBIN_A Human hemoglobin subunit alpha
MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQ
VKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVT
LAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR
"""

    # ---- Conversion 1: FASTQ -> FASTA ----
    print("\n--- 1. FASTQ -> FASTA ---")
    fasta_output = fastq_to_fasta(sample_fastq)
    print(fasta_output)

    # ---- Conversion 2: FASTA -> FASTQ ----
    print("--- 2. FASTA -> FASTQ (default Q40) ---")
    fastq_output = fasta_to_fastq(sample_fasta, default_quality=40)
    # Show first record
    fq_lines = fastq_output.strip().splitlines()
    for line in fq_lines[:4]:
        print(f"  {line[:70]}{'...' if len(line) > 70 else ''}")
    print(f"  ... ({len(fq_lines) // 4} records total)")

    # ---- Conversion 3: FASTA -> Tabular ----
    print("\n--- 3. FASTA -> Tabular (TSV) ---")
    tsv_output = fasta_to_tabular(sample_fasta, delimiter="\t")
    for line in tsv_output.strip().splitlines():
        # Truncate sequence for display
        parts = line.split("\t")
        if len(parts) >= 3 and len(parts[2]) > 30:
            parts[2] = parts[2][:30] + "..."
        print(f"  {chr(9).join(parts)}")

    # ---- Conversion 4: Tabular -> FASTA (round-trip) ----
    print("\n--- 4. Tabular -> FASTA (round-trip) ---")
    fasta_roundtrip = tabular_to_fasta(tsv_output, delimiter="\t")
    original_records = parse_fasta(sample_fasta)
    roundtrip_records = parse_fasta(fasta_roundtrip)

    all_match = True
    for (h1, s1), (h2, s2) in zip(original_records, roundtrip_records):
        match = s1 == s2
        if not match:
            all_match = False
        print(f"  {h1.split()[0]:15s} sequence match: {match}")
    print(f"  Round-trip integrity: {'PASSED' if all_match else 'FAILED'}")

    # ---- Conversion 5: Multi-line -> Single-line FASTA ----
    print("\n--- 5. Multi-line -> Single-line FASTA ---")
    singleline = multiline_to_singleline_fasta(sample_fasta)
    for line in singleline.strip().splitlines():
        if line.startswith(">"):
            print(f"  {line}")
        else:
            print(f"  {line[:60]}... ({len(line)} chars, single line)")

    # ---- Conversion 6: FASTQ -> Tabular ----
    print("\n--- 6. FASTQ -> Tabular (with quality stats) ---")
    fq_tsv = fastq_to_tabular(sample_fastq)
    for line in fq_tsv.strip().splitlines():
        parts = line.split("\t")
        # Truncate long fields
        display = []
        for j, p in enumerate(parts):
            if len(p) > 25:
                display.append(p[:25] + "..")
            else:
                display.append(p)
        print(f"  {'  '.join(display)}")

    # ---- File-based conversion demo ----
    print("\n--- 7. File-based Conversion (FASTQ -> FASTA file) ---")
    tmp_dir = tempfile.mkdtemp()
    input_path = os.path.join(tmp_dir, "reads.fastq")
    output_path = os.path.join(tmp_dir, "reads.fasta")

    with open(input_path, "w") as f:
        f.write(sample_fastq)

    # Read FASTQ, convert, write FASTA
    with open(input_path, "r") as fin:
        fastq_content = fin.read()
    fasta_content = fastq_to_fasta(fastq_content)
    with open(output_path, "w") as fout:
        fout.write(fasta_content)

    in_size = os.path.getsize(input_path)
    out_size = os.path.getsize(output_path)
    print(f"  Input  (FASTQ): {in_size:,} bytes")
    print(f"  Output (FASTA): {out_size:,} bytes")
    print(f"  Size reduction: {(1 - out_size / in_size) * 100:.1f}% "
          f"(quality scores removed)")

    # Clean up
    os.remove(input_path)
    os.remove(output_path)
    os.rmdir(tmp_dir)
    print("\nTemporary files cleaned up.")
