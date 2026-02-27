"""
Problem 69: Validate FASTA and FASTQ File Formats

Biological Context:
    Corrupted or malformatted sequence files can silently cause errors
    in downstream tools:
      - A missing quality line in FASTQ causes alignment tools to crash
      - Non-standard characters in FASTA can produce wrong BLAST results
      - Mismatched sequence/quality lengths corrupt variant calling

    Validation is critical when:
      - Receiving data from sequencing cores or collaborators
      - After file transfers (corruption detection)
      - Before submitting to public databases (SRA, GenBank)
      - As a QC step in automated pipelines

Task:
    Validate FASTA and FASTQ formatted data, reporting all errors found.
    Check structural integrity, valid characters, and internal consistency.
"""

import re


def validate_fasta(fasta_text: str) -> list[str]:
    """
    Validate FASTA format and return a list of error messages.

    Checks:
      1. File starts with '>'
      2. Each record has a header followed by sequence lines
      3. Sequence lines contain only valid characters (ATCGNRYSWKMBDHV-)
      4. No empty sequences
      5. No duplicate IDs

    Args:
        fasta_text: FASTA-formatted string.

    Returns:
        List of error/warning strings. Empty list = valid.
    """
    errors: list[str] = []
    lines = fasta_text.strip().splitlines()

    if not lines:
        errors.append("ERROR: Empty FASTA data")
        return errors

    # Valid nucleotide characters (IUPAC + gap)
    valid_dna = re.compile(r"^[ATCGNRYSWKMBDHVatcgnryswkmbdhv\-\.]+$")
    # Valid protein characters
    valid_protein = re.compile(
        r"^[ACDEFGHIKLMNPQRSTVWYXBZJUOacdefghiklmnpqrstvwyxbzjuo\*\-\.]+$"
    )

    seen_ids: set[str] = set()
    current_header: str | None = None
    current_seq_len = 0
    record_count = 0
    line_num = 0

    for raw_line in lines:
        line_num += 1
        line = raw_line.strip()

        if not line:
            continue  # blank lines are ok

        if line.startswith(">"):
            # Check previous record
            if current_header is not None and current_seq_len == 0:
                errors.append(
                    f"ERROR line {line_num}: Empty sequence for '{current_header}'"
                )

            record_count += 1
            current_header = line[1:].strip()
            current_seq_len = 0

            if not current_header:
                errors.append(f"ERROR line {line_num}: Empty header (just '>')")

            # Check duplicate IDs
            seq_id = current_header.split()[0] if current_header else ""
            if seq_id in seen_ids:
                errors.append(
                    f"WARNING line {line_num}: Duplicate ID '{seq_id}'"
                )
            seen_ids.add(seq_id)

        elif line.startswith("#"):
            continue  # comment line (non-standard but tolerated)

        else:
            # Sequence line
            if current_header is None:
                errors.append(
                    f"ERROR line {line_num}: Sequence data before first header"
                )
                continue

            current_seq_len += len(line)

            # Validate characters
            if not valid_dna.match(line) and not valid_protein.match(line):
                bad_chars = set(re.findall(r"[^ATCGNRYSWKMBDHVatcgnryswkmbdhv\-\.]", line))
                errors.append(
                    f"WARNING line {line_num}: Unusual characters {bad_chars} "
                    f"in sequence (may be protein)"
                )

    # Check last record
    if current_header is not None and current_seq_len == 0:
        errors.append(f"ERROR: Empty sequence for last record '{current_header}'")

    if record_count == 0:
        errors.append("ERROR: No FASTA records found (no '>' headers)")

    return errors


def validate_fastq(fastq_text: str) -> list[str]:
    """
    Validate FASTQ format and return a list of error messages.

    Checks:
      1. Number of lines is a multiple of 4
      2. Line 1 of each record starts with '@'
      3. Line 3 of each record starts with '+'
      4. Sequence length == quality length
      5. Sequence contains only valid bases
      6. Quality scores are in valid Phred+33 ASCII range (! to ~, i.e., 33-126)
      7. No duplicate read IDs

    Args:
        fastq_text: FASTQ-formatted string.

    Returns:
        List of error/warning strings. Empty list = valid.
    """
    errors: list[str] = []
    lines = [l for l in fastq_text.strip().splitlines()]

    if not lines:
        errors.append("ERROR: Empty FASTQ data")
        return errors

    # Remove trailing empty lines
    while lines and not lines[-1].strip():
        lines.pop()

    if len(lines) % 4 != 0:
        errors.append(
            f"ERROR: FASTQ has {len(lines)} lines, not a multiple of 4. "
            f"File may be truncated or corrupted."
        )

    valid_bases = re.compile(r"^[ATCGNatcgn\.]+$")
    seen_ids: set[str] = set()
    record_count = 0

    # Process complete records
    n_complete = (len(lines) // 4) * 4
    for i in range(0, n_complete, 4):
        record_count += 1
        record_num = record_count
        header = lines[i].strip()
        sequence = lines[i + 1].strip()
        separator = lines[i + 2].strip()
        quality = lines[i + 3].strip()

        # Check header
        if not header.startswith("@"):
            errors.append(
                f"ERROR record {record_num} (line {i + 1}): "
                f"Header does not start with '@': '{header[:30]}...'"
            )

        # Check duplicate IDs
        read_id = header[1:].split()[0] if header.startswith("@") else header
        if read_id in seen_ids:
            errors.append(
                f"WARNING record {record_num}: Duplicate read ID '{read_id}'"
            )
        seen_ids.add(read_id)

        # Check separator
        if not separator.startswith("+"):
            errors.append(
                f"ERROR record {record_num} (line {i + 3}): "
                f"Separator line does not start with '+': '{separator[:30]}'"
            )

        # Check sequence characters
        if sequence and not valid_bases.match(sequence):
            bad = set(re.findall(r"[^ATCGNatcgn\.]", sequence))
            errors.append(
                f"WARNING record {record_num}: Invalid bases {bad} in sequence"
            )

        # Check length match
        if len(sequence) != len(quality):
            errors.append(
                f"ERROR record {record_num}: Sequence length ({len(sequence)}) "
                f"!= quality length ({len(quality)})"
            )

        # Check quality score range (Phred+33: ASCII 33-126)
        for j, ch in enumerate(quality):
            if ord(ch) < 33 or ord(ch) > 126:
                errors.append(
                    f"ERROR record {record_num}: Invalid quality character "
                    f"'{ch}' (ASCII {ord(ch)}) at position {j + 1}"
                )
                break  # report only first bad character per record

    if record_count == 0:
        errors.append("ERROR: No complete FASTQ records found")

    return errors


def validate_and_report(data: str, format_type: str) -> None:
    """Validate data and print a human-readable report."""
    print(f"\n  Validating as {format_type}...")

    if format_type.upper() == "FASTA":
        errors = validate_fasta(data)
    elif format_type.upper() == "FASTQ":
        errors = validate_fastq(data)
    else:
        print(f"  Unknown format: {format_type}")
        return

    if not errors:
        print(f"  PASSED: Valid {format_type} format")
    else:
        print(f"  FAILED: {len(errors)} issue(s) found:")
        for err in errors:
            print(f"    - {err}")


if __name__ == "__main__":
    print("=" * 60)
    print("Bioinformatics File Format Validator")
    print("=" * 60)

    # --- Test 1: Valid FASTA ---
    print("\n--- Test 1: Valid FASTA ---")
    valid_fasta = """\
>seq1 Human BRCA1 partial
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
ATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGAC
>seq2 Human TP53 partial
ATGGAGGAGCCGCAGTCAGATCCTAGCGTGAGTTTGCACTGAGGGCCACTGCCTGCCTC
"""
    validate_and_report(valid_fasta, "FASTA")

    # --- Test 2: FASTA with errors ---
    print("\n--- Test 2: FASTA with Errors ---")
    bad_fasta = """\
>seq1 Valid record
ATCGATCGATCGATCG
>
ATCGATCG
>seq1 Duplicate ID
ATCGATCG
>empty_seq
>seq4 Has weird characters
ATCG1234ZZZATCG
"""
    validate_and_report(bad_fasta, "FASTA")

    # --- Test 3: Valid FASTQ ---
    print("\n--- Test 3: Valid FASTQ ---")
    valid_fastq = """\
@read_1 instrument:flowcell:lane
ATCGATCGATCGATCGATCG
+
IIIIIIIIIHHHHHHHHGGG
@read_2 instrument:flowcell:lane
GCTAGCTAGCTAGCTAGCTA
+
BBBBBBCCCCDDDDEEEEEE
"""
    validate_and_report(valid_fastq, "FASTQ")

    # --- Test 4: FASTQ with errors ---
    print("\n--- Test 4: FASTQ with Errors ---")
    bad_fastq = """\
@read_1 valid record
ATCGATCGATCG
+
IIIIIIIIIHHH
read_2_missing_at_sign
GCTAGCTAGCTA
+
BBBBBBCCCCDD
@read_3 seq/qual length mismatch
ATCGATCG
+
IIIII
@read_1 duplicate ID
ATCGATCGATCG
+
IIIIIIIIIHHH
"""
    validate_and_report(bad_fastq, "FASTQ")

    # --- Test 5: Truncated FASTQ ---
    print("\n--- Test 5: Truncated FASTQ (incomplete record) ---")
    truncated_fastq = """\
@read_1
ATCGATCG
+
IIIIIIII
@read_2
GCTAGCTA
+
"""
    validate_and_report(truncated_fastq, "FASTQ")

    # --- Test 6: Empty inputs ---
    print("\n--- Test 6: Empty Inputs ---")
    validate_and_report("", "FASTA")
    validate_and_report("", "FASTQ")

    # Summary
    print("\n" + "=" * 60)
    print("Validation complete.")
    print("=" * 60)
