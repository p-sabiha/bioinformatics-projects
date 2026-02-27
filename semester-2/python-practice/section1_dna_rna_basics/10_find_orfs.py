"""
Problem 10: Find All Open Reading Frames (ORFs)
==================================================
Find all open reading frames in a DNA sequence across all 3 forward
reading frames.

Concept:
    An Open Reading Frame (ORF) is a stretch of DNA that:
    1. Begins with a start codon (ATG)
    2. Ends with a stop codon (TAA, TAG, or TGA)
    3. Has a length that is a multiple of 3

    ORFs are candidate protein-coding regions. Real gene prediction is
    more complex, but finding ORFs is the fundamental first step.

    A single strand has 3 possible reading frames. To be thorough,
    you should also check the 3 frames on the reverse complement
    (6 total), but here we focus on the forward strand.
"""


STOP_CODONS = {"TAA", "TAG", "TGA"}


def find_orfs(dna: str, min_length: int = 6) -> list[dict]:
    """Find all ORFs in the forward strand of a DNA sequence.

    An ORF starts at ATG and ends at the nearest in-frame stop codon.

    Args:
        dna: A DNA sequence string.
        min_length: Minimum ORF length in bases (default 6 = 2 codons).

    Returns:
        List of dicts with keys: 'frame', 'start', 'end', 'length', 'sequence'.
    """
    dna = dna.upper()
    orfs = []

    # Check all 3 reading frames
    for frame in range(3):
        i = frame
        while i <= len(dna) - 3:
            codon = dna[i:i + 3]
            if codon == "ATG":
                # Found a start codon; scan for the in-frame stop
                orf_start = i
                j = i + 3
                while j <= len(dna) - 3:
                    next_codon = dna[j:j + 3]
                    if next_codon in STOP_CODONS:
                        orf_end = j + 3  # Include the stop codon
                        orf_seq = dna[orf_start:orf_end]
                        if len(orf_seq) >= min_length:
                            orfs.append({
                                "frame": frame + 1,
                                "start": orf_start,
                                "end": orf_end,
                                "length": orf_end - orf_start,
                                "sequence": orf_seq,
                            })
                        i = j + 3  # Move past the stop codon
                        break
                    j += 3
                else:
                    # No stop codon found; move on
                    i += 3
                    continue
            else:
                i += 3

    # Sort by start position
    orfs.sort(key=lambda x: x["start"])
    return orfs


if __name__ == "__main__":
    # Test sequence with multiple ORFs
    dna = "AAATGCCCGGGTAAATGAAATTTTGAATGCCCTAGGGGATGAAATAA"

    print(f"Sequence: {dna}")
    print(f"Length:   {len(dna)} bp")
    print()

    orfs = find_orfs(dna, min_length=6)
    print(f"Found {len(orfs)} ORF(s):")
    for i, orf in enumerate(orfs, 1):
        print(f"\n  ORF {i}:")
        print(f"    Frame:    +{orf['frame']}")
        print(f"    Position: {orf['start']}..{orf['end']}")
        print(f"    Length:   {orf['length']} bp ({orf['length'] // 3} codons)")
        print(f"    Sequence: {orf['sequence']}")
