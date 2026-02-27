"""
Problem 57: Write Sequences to FASTA Format

Biological Context:
    After processing sequences (trimming, filtering, assembling), results must
    be written back to FASTA format so other tools (BLAST, BWA, MUSCLE) can
    use them. The convention is to wrap sequence lines at 60 or 80 characters
    for readability, though single-line sequences are also valid.

Task:
    Given a list of (header, sequence) tuples, write them to a properly
    formatted FASTA string/file with sequence lines wrapped at a specified
    width (default 60 characters).
"""

import os
import tempfile


def format_fasta(records: list[tuple[str, str]], line_width: int = 60) -> str:
    """
    Format sequence records into a FASTA string.

    Args:
        records: List of (header, sequence) tuples.
        line_width: Number of characters per sequence line (default 60).

    Returns:
        A FASTA-formatted string.
    """
    lines: list[str] = []

    for header, sequence in records:
        # Header line — add '>' if not already present
        if not header.startswith(">"):
            header = f">{header}"
        lines.append(header)

        # Wrap the sequence at the specified width
        for i in range(0, len(sequence), line_width):
            lines.append(sequence[i:i + line_width])

    return "\n".join(lines) + "\n"


def write_fasta_file(
    records: list[tuple[str, str]],
    filepath: str,
    line_width: int = 60,
) -> None:
    """
    Write sequence records to a FASTA file on disk.

    Args:
        records: List of (header, sequence) tuples.
        filepath: Output file path.
        line_width: Characters per sequence line.
    """
    with open(filepath, "w") as f:
        f.write(format_fasta(records, line_width))


if __name__ == "__main__":
    # --- Sample sequence data ---
    sequences = [
        (
            "INSULIN_human Homo sapiens insulin preprotein",
            "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT"
            "RREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENY"
            "CN",
        ),
        (
            "HEMOGLOBIN_alpha Human hemoglobin subunit alpha",
            "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQ"
            "VKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVT"
            "LAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR",
        ),
        (
            "GFP Green fluorescent protein from Aequorea victoria",
            "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLP"
            "VPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTR"
            "AEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKAN"
            "FKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMV"
            "LLEFVTAAGITHGMDELYK",
        ),
    ]

    print("=" * 60)
    print("FASTA Writer Demo")
    print("=" * 60)

    # Format and display
    fasta_output = format_fasta(sequences, line_width=60)
    print("\nFormatted FASTA output:\n")
    print(fasta_output)

    # Write to a temporary file and read it back to verify
    tmp_dir = tempfile.mkdtemp()
    tmp_path = os.path.join(tmp_dir, "output.fasta")

    write_fasta_file(sequences, tmp_path)
    print(f"Written to temporary file: {tmp_path}")

    with open(tmp_path, "r") as f:
        content = f.read()

    print(f"File size: {len(content)} bytes")
    print(f"Number of header lines: {content.count('>')}")

    # Clean up
    os.remove(tmp_path)
    os.rmdir(tmp_dir)
    print("Temporary file cleaned up.")
