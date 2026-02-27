"""
Problem 11: Find the Longest Open Reading Frame (ORF)
=======================================================
Given a DNA sequence, find the longest ORF across all 6 reading frames
(3 forward + 3 on the reverse complement).

Concept:
    The longest ORF in a sequence is often (but not always) the main
    protein-coding gene. This is a simple gene-finding heuristic.

    For a complete analysis, we check all 6 reading frames:
    - Frames +1, +2, +3 on the forward (sense) strand
    - Frames -1, -2, -3 on the reverse complement (antisense) strand
"""

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}
STOP_CODONS = {"TAA", "TAG", "TGA"}


def reverse_complement(dna: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return "".join(COMPLEMENT[b] for b in reversed(dna.upper()))


def find_orfs_in_strand(dna: str) -> list[dict]:
    """Find all ORFs in one strand across all 3 reading frames."""
    dna = dna.upper()
    orfs = []

    for frame in range(3):
        i = frame
        while i <= len(dna) - 3:
            codon = dna[i:i + 3]
            if codon == "ATG":
                orf_start = i
                j = i + 3
                found_stop = False
                while j <= len(dna) - 3:
                    next_codon = dna[j:j + 3]
                    if next_codon in STOP_CODONS:
                        orf_end = j + 3
                        orfs.append({
                            "start": orf_start,
                            "end": orf_end,
                            "length": orf_end - orf_start,
                            "sequence": dna[orf_start:orf_end],
                            "frame": frame + 1,
                        })
                        i = j + 3
                        found_stop = True
                        break
                    j += 3
                if not found_stop:
                    i += 3
            else:
                i += 3
    return orfs


def find_longest_orf(dna: str) -> dict | None:
    """Find the longest ORF across all 6 reading frames.

    Args:
        dna: A DNA sequence string.

    Returns:
        A dict describing the longest ORF, or None if no ORF is found.
        Includes 'strand' key ('+' or '-') to indicate which strand.
    """
    dna = dna.upper()

    # Forward strand ORFs
    forward_orfs = find_orfs_in_strand(dna)
    for orf in forward_orfs:
        orf["strand"] = "+"

    # Reverse complement ORFs
    rev_comp = reverse_complement(dna)
    reverse_orfs = find_orfs_in_strand(rev_comp)
    for orf in reverse_orfs:
        orf["strand"] = "-"

    all_orfs = forward_orfs + reverse_orfs

    if not all_orfs:
        return None

    return max(all_orfs, key=lambda x: x["length"])


if __name__ == "__main__":
    # A sequence with ORFs on both strands
    dna = "CCCATGAAAGGGCCCTTTTAAATTTTTTATGCCCCCCCCCCCCCCCCCCCCCCTAGAAA"

    print(f"Sequence: {dna}")
    print(f"Rev Comp: {reverse_complement(dna)}")
    print(f"Length:   {len(dna)} bp")
    print()

    # Show all ORFs
    forward = find_orfs_in_strand(dna)
    reverse = find_orfs_in_strand(reverse_complement(dna))
    print(f"Forward strand ORFs: {len(forward)}")
    for orf in forward:
        print(f"  Frame +{orf['frame']}: {orf['sequence']} ({orf['length']} bp)")
    print(f"Reverse strand ORFs: {len(reverse)}")
    for orf in reverse:
        print(f"  Frame -{orf['frame']}: {orf['sequence']} ({orf['length']} bp)")
    print()

    # Longest
    longest = find_longest_orf(dna)
    if longest:
        print(f"Longest ORF:")
        print(f"  Strand:   {longest['strand']}")
        print(f"  Frame:    {longest['strand']}{longest['frame']}")
        print(f"  Length:   {longest['length']} bp ({longest['length'] // 3} codons)")
        print(f"  Sequence: {longest['sequence']}")
    else:
        print("No ORFs found.")
