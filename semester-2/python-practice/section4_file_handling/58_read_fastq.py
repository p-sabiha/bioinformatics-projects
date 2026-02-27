"""
Problem 58: Read FASTQ File

Biological Context:
    FASTQ is the standard output format for high-throughput sequencing
    instruments (Illumina, ONT, PacBio). Unlike FASTA, each FASTQ record
    includes per-base quality scores that indicate the sequencer's confidence
    in each base call. Every read from a sequencing run is stored as a 4-line
    record:
        Line 1: '@' followed by the read identifier
        Line 2: The nucleotide sequence
        Line 3: '+' (optionally followed by the identifier again)
        Line 4: Quality scores (ASCII-encoded Phred+33)

    A typical Illumina run produces millions of these records.

Task:
    Parse FASTQ-formatted text and return structured records containing the
    read ID, sequence, and quality string.
"""


def read_fastq(fastq_text: str) -> list[dict[str, str]]:
    """
    Parse FASTQ-formatted text into a list of record dictionaries.

    Each record dict has keys: 'id', 'sequence', 'quality'.

    Args:
        fastq_text: A string containing FASTQ records (4 lines each).

    Returns:
        List of dicts with 'id', 'sequence', and 'quality' keys.
    """
    records: list[dict[str, str]] = []
    lines = [l for l in fastq_text.strip().splitlines() if l.strip()]

    if len(lines) % 4 != 0:
        raise ValueError(
            f"FASTQ data has {len(lines)} non-empty lines, "
            f"which is not a multiple of 4."
        )

    for i in range(0, len(lines), 4):
        header = lines[i].strip()
        sequence = lines[i + 1].strip()
        separator = lines[i + 2].strip()
        quality = lines[i + 3].strip()

        # Validate the record structure
        if not header.startswith("@"):
            raise ValueError(f"Expected '@' at line {i + 1}, got: {header[:20]}")
        if not separator.startswith("+"):
            raise ValueError(f"Expected '+' at line {i + 3}, got: {separator[:20]}")
        if len(sequence) != len(quality):
            raise ValueError(
                f"Sequence length ({len(sequence)}) != quality length "
                f"({len(quality)}) for read {header}"
            )

        records.append({
            "id": header[1:],  # strip the '@'
            "sequence": sequence,
            "quality": quality,
        })

    return records


def read_fastq_file(filepath: str) -> list[dict[str, str]]:
    """Read and parse a FASTQ file from disk."""
    with open(filepath, "r") as f:
        return read_fastq(f.read())


if __name__ == "__main__":
    # --- Sample FASTQ data (Illumina-style short reads) ---
    sample_fastq = """\
@SRR001234.1 HWI-ST1234:100:ABC12:1:1101:1234:2045 length=75
GATTTGGGGTTCAAAGCAGTATCGATCAAATAGTAAATCCATTTGTTCAACTCACAGTTTNATGCCTAATCAGAT
+
!''*((((***+))%%%++)(%%%%).1***-+*''))**55CCF>>>>>>CCCCCCC65!0*+(((+++++++65
@SRR001234.2 HWI-ST1234:100:ABC12:1:1101:1567:2089 length=75
AACGTTAGCTGAATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC
+
IIIIIHHHHHGGGGGFFFFFFEEEEEDDDDDCCCCCBBBBBAAAA@@@@??????>>>>>>======<<<<<<;;;
@SRR001234.3 HWI-ST1234:100:ABC12:1:1101:1890:2134 length=75
CTTGAAGGCTAATTCAGTGCTCAGCATCGATCGAATCGATCGATCGATCGATCGATCGACTTGAAGGCTAATTCA
+
IIIIIIIIIHHHHHHHHGGGGGGGFFFFFFEEEEEEDDDDDDCCCCCCBBBBBBAAAAAAA@@@@@@?????????
@SRR001234.4 HWI-ST1234:100:ABC12:1:1101:2201:2178 length=75
NNNNNNNNNNATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGAT
+
!!!!!!!!!!!''*((((***+))%%%++)(%%%%).1***-+*''))**55CCF>>>>>>CCCCCCC65AABBCCD
"""

    print("=" * 60)
    print("FASTQ Parser Demo")
    print("=" * 60)

    records = read_fastq(sample_fastq)

    for i, rec in enumerate(records, 1):
        print(f"\nRead {i}:")
        print(f"  ID      : {rec['id'][:50]}...")
        print(f"  Seq len : {len(rec['sequence'])} bp")
        print(f"  Seq (20): {rec['sequence'][:20]}...")
        print(f"  Qual(20): {rec['quality'][:20]}...")

        # Show Phred score range for this read
        phred_scores = [ord(c) - 33 for c in rec["quality"]]
        print(f"  Phred   : min={min(phred_scores)}, max={max(phred_scores)}, "
              f"mean={sum(phred_scores)/len(phred_scores):.1f}")

    print(f"\nTotal reads parsed: {len(records)}")
