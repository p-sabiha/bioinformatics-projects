"""
Problem 68: Extract Subsequence by Coordinates (chr, start, end)

Biological Context:
    Extracting subsequences by genomic coordinates is fundamental to:
      - Pulling out a gene sequence from a reference genome
      - Getting flanking regions around a variant for primer design
      - Extracting exon sequences for expression analysis
      - Retrieving promoter regions for motif analysis

    In practice, tools like `samtools faidx` do this for indexed FASTA files.
    The coordinates follow genomic conventions:
      - 1-based, inclusive (GFF/VCF style): position 1 is the first base
      - 0-based, half-open (BED style): position 0 is before the first base

    This script demonstrates both conventions.

Task:
    Given a dictionary of chromosome sequences, extract subsequences by
    coordinates. Support both 1-based inclusive and 0-based half-open
    coordinate systems.
"""


def parse_fasta_to_dict(fasta_text: str) -> dict[str, str]:
    """
    Parse FASTA text into a dict of {sequence_id: sequence}.

    Only the first word of the header (before any space) is used as the key.
    """
    sequences: dict[str, str] = {}
    current_id: str | None = None
    current_parts: list[str] = []

    for line in fasta_text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                sequences[current_id] = "".join(current_parts)
            current_id = line[1:].split()[0]  # first word only
            current_parts = []
        else:
            current_parts.append(line.upper())

    if current_id is not None:
        sequences[current_id] = "".join(current_parts)

    return sequences


def extract_subsequence_1based(
    sequences: dict[str, str],
    chrom: str,
    start: int,
    end: int,
) -> str:
    """
    Extract a subsequence using 1-based, inclusive coordinates.

    This is the convention used by GFF, VCF, and SAM formats.
    Position 1 = first base. Both start and end are included.

    Args:
        sequences: Dict of {chrom_name: sequence_string}.
        chrom: Chromosome/sequence name.
        start: 1-based start position (inclusive).
        end: 1-based end position (inclusive).

    Returns:
        The extracted subsequence.

    Raises:
        KeyError: If chrom is not found.
        ValueError: If coordinates are out of range.
    """
    if chrom not in sequences:
        raise KeyError(f"Sequence '{chrom}' not found. Available: {list(sequences.keys())}")

    seq = sequences[chrom]
    seq_len = len(seq)

    if start < 1 or end > seq_len or start > end:
        raise ValueError(
            f"Invalid coordinates: {chrom}:{start}-{end} "
            f"(sequence length = {seq_len})"
        )

    # Convert 1-based inclusive to Python 0-based slicing
    return seq[start - 1:end]


def extract_subsequence_0based(
    sequences: dict[str, str],
    chrom: str,
    start: int,
    end: int,
) -> str:
    """
    Extract a subsequence using 0-based, half-open coordinates.

    This is the convention used by BED format and Python slicing.
    Position 0 = first base. Start is included, end is excluded.

    Args:
        sequences: Dict of {chrom_name: sequence_string}.
        chrom: Chromosome/sequence name.
        start: 0-based start position (inclusive).
        end: 0-based end position (exclusive).

    Returns:
        The extracted subsequence.
    """
    if chrom not in sequences:
        raise KeyError(f"Sequence '{chrom}' not found.")

    seq = sequences[chrom]
    seq_len = len(seq)

    if start < 0 or end > seq_len or start >= end:
        raise ValueError(
            f"Invalid coordinates: {chrom}:{start}-{end} "
            f"(sequence length = {seq_len})"
        )

    return seq[start:end]


def extract_with_flanking(
    sequences: dict[str, str],
    chrom: str,
    position: int,
    flank: int = 50,
) -> dict:
    """
    Extract a region centered on a position with flanking bases.

    Useful for extracting context around a variant for primer design.

    Args:
        sequences: Dict of {chrom_name: sequence_string}.
        chrom: Chromosome name.
        position: 1-based position of interest.
        flank: Number of bases on each side.

    Returns:
        Dict with 'upstream', 'base', 'downstream', 'full_region', and coords.
    """
    seq = sequences[chrom]
    seq_len = len(seq)

    # Calculate bounds (clamp to sequence limits)
    start = max(0, position - 1 - flank)
    end = min(seq_len, position + flank)

    upstream_seq = seq[start:position - 1]
    base = seq[position - 1]
    downstream_seq = seq[position:end]

    return {
        "chrom": chrom,
        "position": position,
        "upstream": upstream_seq,
        "base": base,
        "downstream": downstream_seq,
        "full_region": upstream_seq + f"[{base}]" + downstream_seq,
        "region_start_1based": start + 1,
        "region_end_1based": end,
    }


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(complement.get(b, "N") for b in reversed(seq.upper()))


if __name__ == "__main__":
    # --- Sample genome sequences (small for demo) ---
    sample_genome = """\
>chr1 Chromosome 1 (simulated, 200 bp)
ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAA
ATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGAC
CACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAG
TGTCCTTTATGTAAGAAT
>chr7 Chromosome 7 (simulated, 180 bp)
ATGCGACCCTCCGGGACGGCCGGGGCAGCGCTCCTGGCGCTGCTGGCTGCGCTCTGCCC
CGGCGAGTCGGGCTCTGGAGGAAAAGAAAGTTTGCCAAGGCACGAGTAACAAGCTCACGC
AGTTGGGCACTTTTGAAGATCATTTTCTCAGCCTCCAGAGGATGTTCAATAACTGTGAGG
>chrM Mitochondrial DNA (simulated, 120 bp)
GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTT
CGTCTGGGGGGTGTGCACGCGATAGCATTGCGAGACGCTGGAGCCGGAGCACCCTATGTC
"""

    print("=" * 60)
    print("Subsequence Extraction Demo")
    print("=" * 60)

    sequences = parse_fasta_to_dict(sample_genome)

    print(f"\nLoaded {len(sequences)} sequences:")
    for name, seq in sequences.items():
        print(f"  {name}: {len(seq)} bp")

    # --- Demo 1: 1-based extraction (GFF/VCF style) ---
    print("\n--- 1-based Inclusive Extraction (GFF/VCF style) ---")
    queries_1based = [
        ("chr1", 1, 10),
        ("chr1", 1, 3),
        ("chr7", 50, 70),
        ("chrM", 1, 30),
    ]

    for chrom, start, end in queries_1based:
        subseq = extract_subsequence_1based(sequences, chrom, start, end)
        print(f"  {chrom}:{start}-{end} ({end - start + 1} bp): {subseq}")

    # --- Demo 2: 0-based extraction (BED style) ---
    print("\n--- 0-based Half-open Extraction (BED style) ---")
    queries_0based = [
        ("chr1", 0, 10),
        ("chr1", 0, 3),
        ("chr7", 49, 70),
        ("chrM", 0, 30),
    ]

    for chrom, start, end in queries_0based:
        subseq = extract_subsequence_0based(sequences, chrom, start, end)
        print(f"  {chrom}:{start}-{end} ({end - start} bp): {subseq}")

    # --- Demo 3: Coordinate system comparison ---
    print("\n--- Coordinate System Comparison ---")
    print("  Extracting the first 5 bases of chr1:")
    r1 = extract_subsequence_1based(sequences, "chr1", 1, 5)
    r0 = extract_subsequence_0based(sequences, "chr1", 0, 5)
    print(f"    1-based [1, 5] : {r1}")
    print(f"    0-based [0, 5) : {r0}")
    print(f"    Same result: {r1 == r0}")

    # --- Demo 4: Flanking region extraction ---
    print("\n--- Flanking Region Extraction (variant context) ---")
    variant_positions = [
        ("chr1", 50, "A>G"),
        ("chr7", 100, "T>C"),
        ("chrM", 60, "G>A"),
    ]

    for chrom, pos, change in variant_positions:
        result = extract_with_flanking(sequences, chrom, pos, flank=15)
        print(f"\n  Variant: {chrom}:{pos} {change}")
        print(f"  Context: ...{result['upstream'][-15:]}[{result['base']}]{result['downstream'][:15]}...")
        print(f"  Region:  {result['region_start_1based']}-{result['region_end_1based']}")

    # --- Demo 5: Reverse complement for minus-strand genes ---
    print("\n--- Reverse Complement (minus-strand gene) ---")
    forward = extract_subsequence_1based(sequences, "chr1", 1, 30)
    revcomp = reverse_complement(forward)
    print(f"  Forward (+ strand): {forward}")
    print(f"  RevComp (- strand): {revcomp}")
