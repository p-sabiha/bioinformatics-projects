"""
Problem 91: Remove Duplicates from Biological Data

Deduplicate biological data:
- Identical DNA/protein sequences
- Duplicate variant records
- Redundant gene annotations

Uses sets for O(1) membership testing and ordered deduplication strategies.
"""

from typing import Generator


def deduplicate_sequences(
    sequences: list[tuple[str, str]],
) -> list[tuple[str, str]]:
    """Remove duplicate sequences, keeping the first occurrence.

    Two records are duplicates if their sequences are identical
    (headers may differ).

    Args:
        sequences: List of (header, sequence) tuples.

    Returns:
        Deduplicated list preserving original order.
    """
    seen: set[str] = set()
    unique: list[tuple[str, str]] = []
    for header, seq in sequences:
        seq_upper = seq.upper()
        if seq_upper not in seen:
            seen.add(seq_upper)
            unique.append((header, seq))
    return unique


def deduplicate_sequences_lazy(
    records: list[tuple[str, str]],
) -> Generator[tuple[str, str], None, None]:
    """Deduplicate sequences lazily using a generator.

    Args:
        records: Iterable of (header, sequence) tuples.

    Yields:
        Unique (header, sequence) tuples.
    """
    seen: set[str] = set()
    for header, seq in records:
        seq_upper = seq.upper()
        if seq_upper not in seen:
            seen.add(seq_upper)
            yield (header, seq)


def deduplicate_variants(
    variants: list[dict[str, str]],
) -> list[dict[str, str]]:
    """Remove duplicate variant records based on chrom-pos-ref-alt.

    Args:
        variants: List of variant dicts with keys: chrom, pos, ref, alt.

    Returns:
        Deduplicated variant list.
    """
    seen: set[tuple[str, ...]] = set()
    unique: list[dict[str, str]] = []
    for var in variants:
        key = (var["chrom"], var["pos"], var["ref"], var["alt"])
        if key not in seen:
            seen.add(key)
            unique.append(var)
    return unique


def deduplicate_by_key(
    records: list[dict], key_fields: list[str]
) -> list[dict]:
    """Generic deduplication by a set of key fields.

    Args:
        records: List of dictionaries.
        key_fields: Fields to use as the unique key.

    Returns:
        Deduplicated list.
    """
    seen: set[tuple] = set()
    unique: list[dict] = []
    for record in records:
        key = tuple(record.get(f) for f in key_fields)
        if key not in seen:
            seen.add(key)
            unique.append(record)
    return unique


def find_duplicate_groups(
    sequences: list[tuple[str, str]],
) -> dict[str, list[str]]:
    """Group sequences that are identical, returning clusters.

    Args:
        sequences: List of (header, sequence) tuples.

    Returns:
        Dictionary mapping sequence -> list of headers sharing that sequence.
        Only includes sequences with 2+ headers (actual duplicates).
    """
    groups: dict[str, list[str]] = {}
    for header, seq in sequences:
        seq_upper = seq.upper()
        if seq_upper not in groups:
            groups[seq_upper] = []
        groups[seq_upper].append(header)

    # Return only groups with duplicates
    return {seq: headers for seq, headers in groups.items() if len(headers) > 1}


def collapse_identical_reads(
    reads: list[str],
) -> list[tuple[str, int]]:
    """Collapse identical sequencing reads and count occurrences.

    Common in small RNA-seq and UMI-based analyses.

    Args:
        reads: List of read sequences.

    Returns:
        List of (unique_read, count) sorted by count descending.
    """
    counts: dict[str, int] = {}
    for read in reads:
        read_upper = read.upper()
        counts[read_upper] = counts.get(read_upper, 0) + 1
    return sorted(counts.items(), key=lambda x: x[1], reverse=True)


if __name__ == "__main__":
    # --- Deduplicate sequences ---
    print("=== Deduplicate Sequences ===")
    sequences = [
        ("gene_A_v1", "ATGCGATCGA"),
        ("gene_B", "TTTTAAAACCCC"),
        ("gene_A_v2", "ATGCGATCGA"),    # duplicate of gene_A_v1
        ("gene_C", "GCGCGCGCGC"),
        ("gene_B_alt", "TTTTAAAACCCC"),  # duplicate of gene_B
        ("gene_D", "AAAGGGCCCTTT"),
    ]

    print(f"Before: {len(sequences)} records")
    for h, s in sequences:
        print(f"  {h}: {s}")

    unique = deduplicate_sequences(sequences)
    print(f"\nAfter dedup: {len(unique)} records")
    for h, s in unique:
        print(f"  {h}: {s}")

    # --- Find duplicate groups ---
    print("\n=== Duplicate Groups ===")
    dup_groups = find_duplicate_groups(sequences)
    for seq, headers in dup_groups.items():
        print(f"  Sequence '{seq}' shared by: {headers}")

    # --- Deduplicate variants ---
    print("\n=== Deduplicate Variants ===")
    variants = [
        {"chrom": "chr1", "pos": "12345", "ref": "A", "alt": "G", "source": "caller1"},
        {"chrom": "chr1", "pos": "67890", "ref": "C", "alt": "T", "source": "caller1"},
        {"chrom": "chr1", "pos": "12345", "ref": "A", "alt": "G", "source": "caller2"},  # dup
        {"chrom": "chr2", "pos": "11111", "ref": "G", "alt": "A", "source": "caller1"},
        {"chrom": "chr1", "pos": "67890", "ref": "C", "alt": "T", "source": "caller2"},  # dup
    ]

    print(f"Before: {len(variants)} variants")
    unique_vars = deduplicate_variants(variants)
    print(f"After: {len(unique_vars)} unique variants")
    for v in unique_vars:
        print(f"  {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} (source: {v['source']})")

    # --- Collapse reads ---
    print("\n=== Collapse Identical Reads ===")
    reads = [
        "ATGCGATCGA", "TTTTAAAA", "ATGCGATCGA", "ATGCGATCGA",
        "GCGCGCGCGC", "TTTTAAAA", "ATGCGATCGA", "AAACCCGGGTTT",
        "GCGCGCGCGC", "GCGCGCGCGC",
    ]
    print(f"Total reads: {len(reads)}")
    collapsed = collapse_identical_reads(reads)
    print(f"Unique reads: {len(collapsed)}")
    for read, count in collapsed:
        print(f"  {read}: {count} copies")

    # --- Generic deduplication ---
    print("\n=== Generic Key-Based Deduplication ===")
    annotations = [
        {"gene": "BRCA1", "chr": "17", "type": "exon", "exon_num": 1},
        {"gene": "BRCA1", "chr": "17", "type": "exon", "exon_num": 2},
        {"gene": "BRCA1", "chr": "17", "type": "exon", "exon_num": 1},  # dup
        {"gene": "TP53", "chr": "17", "type": "exon", "exon_num": 1},
    ]
    unique_annot = deduplicate_by_key(annotations, ["gene", "type", "exon_num"])
    print(f"Before: {len(annotations)}, After: {len(unique_annot)}")
    for a in unique_annot:
        print(f"  {a['gene']} {a['type']} #{a['exon_num']}")
