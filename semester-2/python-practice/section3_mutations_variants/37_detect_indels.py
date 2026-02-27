"""
Problem 37: Detect InDels Between Reference and Sample Sequences

Biological Context:
    InDels (Insertions and Deletions) are a type of genetic variation where bases
    are either inserted into or deleted from a DNA sequence compared to a reference.
    InDels can cause frameshifts in coding regions, potentially disrupting protein
    function. They range from single-base to thousands of bases in length.

    Unlike SNPs (single base substitutions), InDels change the length of the
    sequence. A simple approach to detect them is pairwise alignment, but here
    we use a simplified method: compare aligned sequences where gaps are represented
    by '-' characters.

Task:
    Given a reference sequence and a sample sequence (both already aligned, with
    gaps shown as '-'), detect insertions and deletions.
"""


def detect_indels(ref_aligned: str, sample_aligned: str) -> list[dict]:
    """
    Detect insertions and deletions from pre-aligned sequences.

    Conventions:
        - A '-' in the reference means the sample has an INSERTION at that position.
        - A '-' in the sample means the sample has a DELETION at that position.

    Args:
        ref_aligned: Reference sequence with gap characters '-'.
        sample_aligned: Sample sequence with gap characters '-'.

    Returns:
        List of dicts with keys:
            - 'type': 'insertion' or 'deletion'
            - 'position': 1-based position in the alignment
            - 'length': number of consecutive gap characters
            - 'bases': the inserted or deleted bases
    """
    if len(ref_aligned) != len(sample_aligned):
        raise ValueError("Aligned sequences must be the same length.")

    indels = []
    i = 0
    while i < len(ref_aligned):
        # Deletion: gap in sample, base in reference
        if sample_aligned[i] == '-' and ref_aligned[i] != '-':
            start = i
            deleted_bases = []
            while i < len(ref_aligned) and sample_aligned[i] == '-':
                deleted_bases.append(ref_aligned[i])
                i += 1
            indels.append({
                "type": "deletion",
                "position": start + 1,
                "length": len(deleted_bases),
                "bases": "".join(deleted_bases),
            })
        # Insertion: gap in reference, base in sample
        elif ref_aligned[i] == '-' and sample_aligned[i] != '-':
            start = i
            inserted_bases = []
            while i < len(ref_aligned) and ref_aligned[i] == '-':
                inserted_bases.append(sample_aligned[i])
                i += 1
            indels.append({
                "type": "insertion",
                "position": start + 1,
                "length": len(inserted_bases),
                "bases": "".join(inserted_bases),
            })
        else:
            i += 1

    return indels


def format_indel_report(indels: list[dict]) -> str:
    """Return a human-readable report of detected InDels."""
    if not indels:
        return "No InDels detected."
    lines = [f"Detected {len(indels)} InDel(s):"]
    for indel in indels:
        label = "INS" if indel["type"] == "insertion" else "DEL"
        lines.append(
            f"  [{label}] Position {indel['position']}, "
            f"Length {indel['length']}, Bases: {indel['bases']}"
        )
    return "\n".join(lines)


if __name__ == "__main__":
    # --- Example 1: Simple insertion and deletion ---
    # The sample has a 2-base insertion (TT) and a 3-base deletion (GAT)
    ref_aligned     = "ATCG--ATCGATCGATGATCG"
    sample_aligned  = "ATCGTTATCGATCG---ATCG"
    #                      ^^ins          ^^^del

    print("Aligned Reference:", ref_aligned)
    print("Aligned Sample:   ", sample_aligned)
    print()

    indels = detect_indels(ref_aligned, sample_aligned)
    print(format_indel_report(indels))

    # --- Example 2: Multiple events ---
    print("\n--- Second example ---")
    ref2 = "GATTACA--GATTACAGATTACA"
    sam2 = "GA--ACACGGATTACAGATTACA"
    print(f"Ref: {ref2}")
    print(f"Sam: {sam2}")
    print()
    indels2 = detect_indels(ref2, sam2)
    print(format_indel_report(indels2))
