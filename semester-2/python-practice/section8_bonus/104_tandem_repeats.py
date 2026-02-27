"""
Problem 104: Detect Tandem Repeats in DNA

Tandem repeats are consecutive copies of a short motif (e.g., CAGCAGCAG).
They are biologically significant:
  - Microsatellites (2-6 bp units): used in forensics, population genetics
  - Minisatellites (10-60 bp): associated with recombination hotspots
  - Trinucleotide repeats: Huntington's (CAG), Fragile X (CGG)
"""


def find_tandem_repeats(
    sequence: str,
    min_unit_size: int = 1,
    max_unit_size: int = 10,
    min_copies: int = 3,
) -> list[dict]:
    """Detect tandem repeats of varying unit sizes.

    For each possible repeat unit length, scan the sequence for
    consecutive copies of that unit.

    Args:
        sequence: DNA string.
        min_unit_size: Minimum repeat unit length.
        max_unit_size: Maximum repeat unit length.
        min_copies: Minimum number of consecutive copies.

    Returns:
        List of repeat dicts with start, end, unit, copies, total_length.
    """
    seq = sequence.upper()
    n = len(seq)
    repeats = []

    for unit_size in range(min_unit_size, min(max_unit_size + 1, n // min_copies + 1)):
        i = 0
        while i <= n - unit_size * min_copies:
            unit = seq[i:i + unit_size]
            # Count consecutive copies of this unit
            copies = 1
            j = i + unit_size
            while j + unit_size <= n and seq[j:j + unit_size] == unit:
                copies += 1
                j += unit_size

            if copies >= min_copies:
                repeats.append({
                    "start": i,
                    "end": j,
                    "unit": unit,
                    "unit_size": unit_size,
                    "copies": copies,
                    "total_length": j - i,
                    "sequence": seq[i:j],
                })
                i = j  # Skip past this repeat
            else:
                i += 1

    # Sort by start position, then by total length descending
    repeats.sort(key=lambda r: (r["start"], -r["total_length"]))

    # Remove shorter repeats that are subsets of longer ones at same position
    filtered = []
    for r in repeats:
        is_subset = False
        for existing in filtered:
            if r["start"] >= existing["start"] and r["end"] <= existing["end"]:
                is_subset = True
                break
        if not is_subset:
            filtered.append(r)

    return filtered


def find_trinucleotide_repeats(
    sequence: str, min_copies: int = 3
) -> list[dict]:
    """Specifically find trinucleotide (3-bp) repeats.

    Trinucleotide repeat expansions cause diseases like:
    - Huntington's disease (CAG)
    - Fragile X syndrome (CGG)
    - Myotonic dystrophy (CTG)
    - Friedreich's ataxia (GAA)

    Args:
        sequence: DNA string.
        min_copies: Minimum copies to report.

    Returns:
        List of trinucleotide repeat dicts.
    """
    return find_tandem_repeats(
        sequence,
        min_unit_size=3,
        max_unit_size=3,
        min_copies=min_copies,
    )


def find_microsatellites(
    sequence: str, min_copies: int = 4
) -> list[dict]:
    """Find microsatellites (short tandem repeats with unit size 2-6 bp).

    Microsatellites are highly polymorphic and used for:
    - DNA fingerprinting
    - Population genetics
    - Forensic identification

    Args:
        sequence: DNA string.
        min_copies: Minimum repeats to count as microsatellite.

    Returns:
        List of microsatellite dicts.
    """
    return find_tandem_repeats(
        sequence,
        min_unit_size=2,
        max_unit_size=6,
        min_copies=min_copies,
    )


def classify_repeat(repeat: dict) -> str:
    """Classify a tandem repeat by unit size.

    Args:
        repeat: Repeat dict from find_tandem_repeats.

    Returns:
        Classification string.
    """
    unit_size = repeat["unit_size"]
    if unit_size == 1:
        return "Homopolymer"
    elif unit_size <= 6:
        return "Microsatellite (STR)"
    elif unit_size <= 60:
        return "Minisatellite"
    else:
        return "Satellite"


def check_pathogenic_repeats(
    sequence: str,
) -> list[dict]:
    """Check for known pathogenic trinucleotide repeat expansions.

    Args:
        sequence: DNA string to scan.

    Returns:
        List of findings with disease association.
    """
    pathogenic_units = {
        "CAG": {"disease": "Huntington's disease", "threshold": 36},
        "CGG": {"disease": "Fragile X syndrome", "threshold": 55},
        "CTG": {"disease": "Myotonic dystrophy type 1", "threshold": 50},
        "GAA": {"disease": "Friedreich's ataxia", "threshold": 66},
        "GCC": {"disease": "Fragile XE syndrome", "threshold": 200},
    }

    findings = []
    repeats = find_trinucleotide_repeats(sequence, min_copies=3)

    for repeat in repeats:
        unit = repeat["unit"]
        if unit in pathogenic_units:
            info = pathogenic_units[unit]
            is_expanded = repeat["copies"] >= info["threshold"]
            findings.append({
                "unit": unit,
                "copies": repeat["copies"],
                "position": f"{repeat['start']}-{repeat['end']}",
                "disease": info["disease"],
                "threshold": info["threshold"],
                "status": "EXPANDED (pathogenic)" if is_expanded else "Normal range",
            })

    return findings


if __name__ == "__main__":
    # --- Test with known tandem repeats ---
    print("=== Tandem Repeat Detection ===")
    test_seq = (
        "ATGCGA"
        "CAGCAGCAGCAGCAGCAGCAG"  # 7x CAG (Huntington's-like)
        "TTTT"
        "ATATATATATATATATAT"      # 9x AT (microsatellite)
        "GCGCGC"
        "AAAAAAAAAA"              # 10x A (homopolymer)
        "TGATCG"
    )

    print(f"Sequence: {test_seq}")
    print(f"Length: {len(test_seq)} bp\n")

    repeats = find_tandem_repeats(test_seq, min_unit_size=1, max_unit_size=6, min_copies=3)
    print(f"Found {len(repeats)} tandem repeat regions:")
    for r in repeats:
        classification = classify_repeat(r)
        print(f"\n  Position {r['start']}-{r['end']}: '{r['unit']}' x {r['copies']}")
        print(f"    Total length: {r['total_length']} bp")
        print(f"    Sequence: {r['sequence']}")
        print(f"    Type: {classification}")

    # --- Trinucleotide repeats ---
    print("\n=== Trinucleotide Repeats ===")
    tri_repeats = find_trinucleotide_repeats(test_seq, min_copies=3)
    for r in tri_repeats:
        print(f"  {r['unit']} x {r['copies']} at position {r['start']}")

    # --- Microsatellites ---
    print("\n=== Microsatellites ===")
    micro = find_microsatellites(test_seq, min_copies=3)
    for r in micro:
        print(f"  {r['unit']} x {r['copies']} (unit_size={r['unit_size']})")

    # --- Pathogenic repeat check ---
    print("\n=== Pathogenic Repeat Check ===")
    # Simulate a sequence with expanded CAG repeat
    pathogenic_seq = "ATGCGA" + "CAG" * 40 + "TTTTT" + "CGG" * 10 + "AAAA"
    print(f"Test sequence with CAG x 40 and CGG x 10:")
    findings = check_pathogenic_repeats(pathogenic_seq)
    for f in findings:
        print(f"  {f['unit']} x {f['copies']} at {f['position']}")
        print(f"    Disease: {f['disease']}")
        print(f"    Threshold: {f['threshold']} copies")
        print(f"    Status: {f['status']}")
