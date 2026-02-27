"""
Problem 56: Read FASTA File

Biological Context:
    FASTA is the most widely used format for representing nucleotide or protein
    sequences. Each record starts with a header line beginning with '>' followed
    by a sequence identifier and optional description. The subsequent lines
    contain the actual sequence data. A single FASTA file can hold multiple
    records (multi-FASTA). Genome assemblies, protein databases (UniProt),
    and reference sequences are all distributed in FASTA format.

Format:
    >sequence_id description
    ATCGATCG...
    ATCGATCG...

Task:
    Parse FASTA-formatted text and return a list of (header, sequence) tuples.
    Handle multi-line sequences and multiple records.
"""


def read_fasta(fasta_text: str) -> list[tuple[str, str]]:
    """
    Parse FASTA-formatted text into a list of (header, sequence) tuples.

    Args:
        fasta_text: A string containing one or more FASTA records.

    Returns:
        A list of tuples where each tuple is (header_line, full_sequence).
    """
    records: list[tuple[str, str]] = []
    current_header: str | None = None
    current_seq_parts: list[str] = []

    for line in fasta_text.strip().splitlines():
        line = line.strip()
        if not line:
            continue  # skip blank lines

        if line.startswith(">"):
            # Save the previous record if one exists
            if current_header is not None:
                records.append((current_header, "".join(current_seq_parts)))
            # Start a new record
            current_header = line[1:].strip()  # remove '>' and leading space
            current_seq_parts = []
        else:
            # Continuation of the current sequence
            current_seq_parts.append(line)

    # Don't forget the last record
    if current_header is not None:
        records.append((current_header, "".join(current_seq_parts)))

    return records


def read_fasta_file(filepath: str) -> list[tuple[str, str]]:
    """
    Read a FASTA file from disk and parse it.

    Args:
        filepath: Path to the FASTA file.

    Returns:
        A list of (header, sequence) tuples.
    """
    with open(filepath, "r") as f:
        return read_fasta(f.read())


if __name__ == "__main__":
    # --- Sample multi-FASTA data (inline) ---
    sample_fasta = """\
>BRCA1_exon11 Homo sapiens breast cancer 1 gene, exon 11
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
ATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGAC
CACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAG

>TP53_cds Homo sapiens tumor protein p53 coding sequence
ATGGAGGAGCCGCAGTCAGATCCTAGCGTGAGTTTGCACTGAGGGCCACTGCCTGCCTC
CCAGCTACTCGGGAGTCGATGCTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTC

>EGFR_partial Epidermal growth factor receptor partial mRNA
ATGCGACCCTCCGGGACGGCCGGGGCAGCGCTCCTGGCGCTGCTGGCTGCGCTCTGCCC
CGGCGAGTCGGGCTCTGGAGGAAAAGAAAGTTTGCCAAGGCACGAGTAACAAGCTCACGC
"""

    print("=" * 60)
    print("FASTA Parser Demo")
    print("=" * 60)

    records = read_fasta(sample_fasta)

    for i, (header, seq) in enumerate(records, 1):
        print(f"\nRecord {i}:")
        print(f"  Header : {header}")
        print(f"  Length : {len(seq)} bp")
        print(f"  First 50: {seq[:50]}...")
        print(f"  Last  20: ...{seq[-20:]}")

    print(f"\nTotal records parsed: {len(records)}")
