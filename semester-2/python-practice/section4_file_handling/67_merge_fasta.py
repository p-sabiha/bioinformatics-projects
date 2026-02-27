"""
Problem 67: Merge Multiple FASTA Files/Records into One

Biological Context:
    Merging FASTA sequences is a common preprocessing step:
      - Combining chromosome-level FASTA files into a whole-genome reference
      - Pooling protein sequences from multiple organisms for phylogenetics
      - Merging contig files from different assemblers
      - Creating custom databases for BLAST searches

    When merging, it is important to:
      - Check for duplicate sequence IDs (can cause problems downstream)
      - Optionally rename sequences to avoid ID collisions
      - Maintain consistent line wrapping

Task:
    Merge multiple FASTA data sources into a single FASTA output.
    Handle duplicate detection and optional renaming.
"""

import os
import tempfile


def parse_fasta(fasta_text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into (header, sequence) tuples."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_parts: list[str] = []

    for line in fasta_text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_parts)))
            header = line[1:].strip()
            seq_parts = []
        else:
            seq_parts.append(line)

    if header is not None:
        records.append((header, "".join(seq_parts)))

    return records


def format_fasta(records: list[tuple[str, str]], line_width: int = 60) -> str:
    """Format records into a FASTA string with wrapped sequences."""
    lines: list[str] = []
    for header, seq in records:
        lines.append(f">{header}")
        for i in range(0, len(seq), line_width):
            lines.append(seq[i:i + line_width])
    return "\n".join(lines) + "\n"


def merge_fasta_records(
    *fasta_sources: str,
    check_duplicates: bool = True,
    rename_duplicates: bool = False,
) -> tuple[list[tuple[str, str]], list[str]]:
    """
    Merge multiple FASTA text sources into a single list of records.

    Args:
        *fasta_sources: Variable number of FASTA-formatted strings.
        check_duplicates: If True, detect duplicate sequence IDs.
        rename_duplicates: If True, rename duplicates by appending _2, _3, etc.

    Returns:
        Tuple of (merged_records, warnings).
    """
    merged: list[tuple[str, str]] = []
    warnings: list[str] = []
    seen_ids: dict[str, int] = {}  # id -> count

    for source_idx, fasta_text in enumerate(fasta_sources, 1):
        records = parse_fasta(fasta_text)

        for header, seq in records:
            # Extract the ID (first word of header)
            seq_id = header.split()[0]

            if check_duplicates and seq_id in seen_ids:
                seen_ids[seq_id] += 1
                if rename_duplicates:
                    new_id = f"{seq_id}_{seen_ids[seq_id]}"
                    # Replace just the ID portion in the header
                    new_header = header.replace(seq_id, new_id, 1)
                    warnings.append(
                        f"Renamed duplicate '{seq_id}' -> '{new_id}' "
                        f"(from source {source_idx})"
                    )
                    merged.append((new_header, seq))
                else:
                    warnings.append(
                        f"Duplicate ID '{seq_id}' found in source {source_idx} "
                        f"(kept both)"
                    )
                    merged.append((header, seq))
            else:
                seen_ids[seq_id] = 1
                merged.append((header, seq))

    return merged, warnings


def merge_fasta_files(
    filepaths: list[str],
    output_path: str,
    check_duplicates: bool = True,
    rename_duplicates: bool = False,
) -> list[str]:
    """
    Merge multiple FASTA files into a single output file.

    Args:
        filepaths: List of input FASTA file paths.
        output_path: Output merged FASTA file path.
        check_duplicates: Check for duplicate IDs.
        rename_duplicates: Rename duplicate IDs.

    Returns:
        List of warnings.
    """
    sources = []
    for fp in filepaths:
        with open(fp, "r") as f:
            sources.append(f.read())

    merged, warnings = merge_fasta_records(
        *sources,
        check_duplicates=check_duplicates,
        rename_duplicates=rename_duplicates,
    )

    with open(output_path, "w") as f:
        f.write(format_fasta(merged))

    return warnings


if __name__ == "__main__":
    print("=" * 60)
    print("FASTA Merge Demo")
    print("=" * 60)

    # --- Source 1: Human tumor suppressors ---
    source1 = """\
>TP53 Homo sapiens tumor protein p53
ATGGAGGAGCCGCAGTCAGATCCTAGCGTGAGTTTGCACTGAGGGCCACTGCCTGCCTC
CCAGCTACTCGGGAGTCGATGCTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTC
>BRCA1 Homo sapiens breast cancer 1
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
ATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGAC
>RB1 Retinoblastoma protein
ATGCCGCCCAAAACCCCCCGAAAAACGGCCGCCTCCCCTCCCCGGTCGGCCTTCCCAAGC
"""

    # --- Source 2: Oncogenes ---
    source2 = """\
>EGFR Epidermal growth factor receptor
ATGCGACCCTCCGGGACGGCCGGGGCAGCGCTCCTGGCGCTGCTGGCTGCGCTCTGCCC
>KRAS KRAS proto-oncogene GTPase
ATGACTGAATATAAACTTGTGGTAGTTGGAGCTGGTGGCGTAGGCAAGAGTGCCTTGACG
>BRAF Serine/threonine-protein kinase B-raf
ATGGCGGCGCTGAGCGGTGGCGGTGGTGGCGGCGCGGAGCCGGGCCAGGCTCTGTTCAA
"""

    # --- Source 3: Has a duplicate (TP53 again) ---
    source3 = """\
>TP53 Mus musculus tumor protein p53 (mouse ortholog)
ATGGAGGAGCCACAGTCAGATCCTAGCAGAAGCTTGCACTGAGGGCCACTGCCCGCCTC
>MYC MYC proto-oncogene
ATGCCCCTCAACGTTAGCTTCACCAACAGGAACTATGACCTCGACTACGACTCGGTGCAG
"""

    # --- Merge without renaming ---
    print("\n--- Merge (keep duplicates as-is) ---")
    merged, warnings = merge_fasta_records(
        source1, source2, source3,
        check_duplicates=True,
        rename_duplicates=False,
    )
    print(f"  Total records: {len(merged)}")
    for w in warnings:
        print(f"  WARNING: {w}")
    for header, seq in merged:
        seq_id = header.split()[0]
        print(f"  {seq_id:8s} ({len(seq):3d} bp) {header[:50]}")

    # --- Merge with renaming duplicates ---
    print("\n--- Merge (rename duplicates) ---")
    merged2, warnings2 = merge_fasta_records(
        source1, source2, source3,
        check_duplicates=True,
        rename_duplicates=True,
    )
    print(f"  Total records: {len(merged2)}")
    for w in warnings2:
        print(f"  RENAMED: {w}")
    for header, seq in merged2:
        seq_id = header.split()[0]
        print(f"  {seq_id:8s} ({len(seq):3d} bp) {header[:50]}")

    # --- File-based merge demo ---
    print("\n--- File-based Merge ---")
    tmp_dir = tempfile.mkdtemp()
    file1 = os.path.join(tmp_dir, "tumor_suppressors.fasta")
    file2 = os.path.join(tmp_dir, "oncogenes.fasta")
    file3 = os.path.join(tmp_dir, "orthologs.fasta")
    output = os.path.join(tmp_dir, "merged.fasta")

    with open(file1, "w") as f:
        f.write(source1)
    with open(file2, "w") as f:
        f.write(source2)
    with open(file3, "w") as f:
        f.write(source3)

    file_warnings = merge_fasta_files(
        [file1, file2, file3], output,
        check_duplicates=True, rename_duplicates=True,
    )

    output_size = os.path.getsize(output)
    with open(output, "r") as f:
        content = f.read()
    record_count = content.count(">")

    print(f"  Input files: 3")
    print(f"  Output file: {output_size:,} bytes, {record_count} records")
    for w in file_warnings:
        print(f"  {w}")

    # Show merged output
    print(f"\n--- Merged FASTA Output ---")
    print(format_fasta(merged2))

    # Clean up
    for fp in [file1, file2, file3, output]:
        os.remove(fp)
    os.rmdir(tmp_dir)
    print("Temporary files cleaned up.")
