"""
Problem 31: Translate Alignment Positions to Genome Positions

When a read or query sequence is aligned to a reference genome, the alignment
introduces gaps. This means positions in the alignment do NOT directly
correspond to positions in the original genome.

Converting between coordinate systems is essential for:
    - Reporting variant positions in genome coordinates.
    - Mapping features from alignment space to genome space.
    - Annotating mutations at their true genomic loci.

Coordinate systems:
    - Alignment position: Column index in the alignment (includes gap columns).
    - Genome position: Position in the ungapped reference sequence.
    - Query position: Position in the ungapped query sequence.
"""


def build_alignment_to_genome_map(aligned_ref: str, genome_start: int = 0) -> dict[int, int | None]:
    """
    Build a mapping from alignment column positions to genome positions.

    Args:
        aligned_ref: The reference sequence from the alignment (with gaps '-').
        genome_start: The starting position of this alignment in the genome
                      (0-indexed). Default is 0.

    Returns:
        Dict mapping alignment_position -> genome_position.
        Gap columns map to None (no corresponding genome position).
    """
    mapping: dict[int, int | None] = {}
    genome_pos = genome_start

    for aln_pos in range(len(aligned_ref)):
        if aligned_ref[aln_pos] == "-":
            # Gap in reference = insertion in query; no genome position
            mapping[aln_pos] = None
        else:
            mapping[aln_pos] = genome_pos
            genome_pos += 1

    return mapping


def build_genome_to_alignment_map(aligned_ref: str, genome_start: int = 0) -> dict[int, int]:
    """
    Build the reverse mapping: genome position -> alignment column.

    Args:
        aligned_ref: The reference sequence from the alignment (with gaps).
        genome_start: Starting genome position.

    Returns:
        Dict mapping genome_position -> alignment_position.
    """
    mapping: dict[int, int] = {}
    genome_pos = genome_start

    for aln_pos in range(len(aligned_ref)):
        if aligned_ref[aln_pos] != "-":
            mapping[genome_pos] = aln_pos
            genome_pos += 1

    return mapping


def build_query_position_map(aligned_query: str) -> dict[int, int | None]:
    """
    Build a mapping from alignment column to query (read) position.

    Args:
        aligned_query: The query sequence from the alignment (with gaps).

    Returns:
        Dict mapping alignment_position -> query_position (or None for gaps).
    """
    mapping: dict[int, int | None] = {}
    query_pos = 0

    for aln_pos in range(len(aligned_query)):
        if aligned_query[aln_pos] == "-":
            mapping[aln_pos] = None
        else:
            mapping[aln_pos] = query_pos
            query_pos += 1

    return mapping


def translate_positions(
    aligned_ref: str,
    aligned_query: str,
    genome_start: int = 0,
) -> list[dict]:
    """
    Create a complete position translation table for an alignment.

    Args:
        aligned_ref: Aligned reference sequence.
        aligned_query: Aligned query sequence.
        genome_start: Starting genome position of the alignment.

    Returns:
        List of dicts, one per alignment column, with keys:
            aln_pos: Alignment column index.
            genome_pos: Genome position (None if gap in ref).
            query_pos: Query position (None if gap in query).
            ref_base: Reference base at this column.
            query_base: Query base at this column.
            status: 'match', 'mismatch', 'insertion', or 'deletion'.
    """
    ref_map = build_alignment_to_genome_map(aligned_ref, genome_start)
    query_map = build_query_position_map(aligned_query)

    table = []
    for aln_pos in range(len(aligned_ref)):
        ref_base = aligned_ref[aln_pos]
        query_base = aligned_query[aln_pos]

        if ref_base == "-":
            status = "insertion"   # insertion in query
        elif query_base == "-":
            status = "deletion"    # deletion from query
        elif ref_base == query_base:
            status = "match"
        else:
            status = "mismatch"

        table.append({
            "aln_pos": aln_pos,
            "genome_pos": ref_map[aln_pos],
            "query_pos": query_map[aln_pos],
            "ref_base": ref_base,
            "query_base": query_base,
            "status": status,
        })

    return table


def find_variants_in_genome_coords(
    aligned_ref: str,
    aligned_query: str,
    genome_start: int = 0,
) -> list[dict]:
    """
    Find all variants (mismatches, insertions, deletions) and report
    them in genome coordinates.
    """
    table = translate_positions(aligned_ref, aligned_query, genome_start)
    variants = []

    for entry in table:
        if entry["status"] != "match":
            variants.append({
                "genome_pos": entry["genome_pos"],
                "query_pos": entry["query_pos"],
                "ref_base": entry["ref_base"],
                "query_base": entry["query_base"],
                "type": entry["status"],
            })

    return variants


if __name__ == "__main__":
    # --- Example 1: Simple alignment with a known genome start ---
    print("=" * 65)
    print("Translating Alignment Positions to Genome Coordinates")
    print("=" * 65)

    # This alignment starts at genome position 100
    aligned_ref   = "ATCG--ATCGATCG"
    aligned_query = "ATCGCCATCG--CG"
    genome_start = 100

    print(f"\nAlignment (starts at genome position {genome_start}):")
    print(f"  Reference: {aligned_ref}")
    print(f"  Query:     {aligned_query}")

    # Build mappings
    aln_to_genome = build_alignment_to_genome_map(aligned_ref, genome_start)
    genome_to_aln = build_genome_to_alignment_map(aligned_ref, genome_start)

    print(f"\nAlignment-to-Genome Position Map:")
    print(f"  {'Aln Pos':>7}  {'Ref Base':>8}  {'Genome Pos':>10}")
    print(f"  {'-------':>7}  {'--------':>8}  {'----------':>10}")
    for aln_pos in range(len(aligned_ref)):
        gpos = aln_to_genome[aln_pos]
        gpos_str = str(gpos) if gpos is not None else "- (gap)"
        print(f"  {aln_pos:>7}  {aligned_ref[aln_pos]:>8}  {gpos_str:>10}")

    # --- Full translation table ---
    print(f"\n{'=' * 65}")
    print("Complete Position Translation Table:")
    print(f"{'=' * 65}")

    table = translate_positions(aligned_ref, aligned_query, genome_start)
    print(f"  {'Aln':>3}  {'Genome':>6}  {'Query':>5}  {'Ref':>3}  {'Qry':>3}  {'Status'}")
    print(f"  {'---':>3}  {'------':>6}  {'-----':>5}  {'---':>3}  {'---':>3}  {'------'}")
    for row in table:
        gp = str(row["genome_pos"]) if row["genome_pos"] is not None else "-"
        qp = str(row["query_pos"]) if row["query_pos"] is not None else "-"
        print(f"  {row['aln_pos']:>3}  {gp:>6}  {qp:>5}  {row['ref_base']:>3}  "
              f"{row['query_base']:>3}  {row['status']}")

    # --- Variants in genome coordinates ---
    print(f"\n{'=' * 65}")
    print("Variants in Genome Coordinates:")
    print(f"{'=' * 65}")

    variants = find_variants_in_genome_coords(aligned_ref, aligned_query, genome_start)
    for v in variants:
        gp = v["genome_pos"] if v["genome_pos"] is not None else "N/A"
        print(f"  {v['type'].upper():>10} at genome pos {gp}: "
              f"ref={v['ref_base']} query={v['query_base']}")

    # --- Example 2: Reverse lookup ---
    print(f"\n{'=' * 65}")
    print("Reverse Lookup: Genome Position -> Alignment Column")
    print(f"{'=' * 65}")
    for gpos in [100, 103, 106, 109]:
        if gpos in genome_to_aln:
            aln_col = genome_to_aln[gpos]
            print(f"  Genome pos {gpos} -> Alignment column {aln_col} "
                  f"(ref={aligned_ref[aln_col]}, query={aligned_query[aln_col]})")
        else:
            print(f"  Genome pos {gpos} -> Not in this alignment")
