"""
Problem 105: Identify Restriction Enzyme Cut Sites

Restriction enzymes cut DNA at specific recognition sequences.
This is fundamental to molecular cloning, Southern blotting, and
RFLP analysis. Each enzyme has a specific recognition site and
cut position within that site.
"""

import re
from typing import Optional


# Common restriction enzyme database
# Each enzyme has: recognition sequence, cut position (0-based from 5' end)
# Some sites use IUPAC ambiguity codes (R=A|G, Y=C|T, N=any, etc.)
RESTRICTION_ENZYMES: dict[str, dict] = {
    "EcoRI":   {"site": "GAATTC", "cut_pos": 1, "overhang": "5'"},
    "BamHI":   {"site": "GGATCC", "cut_pos": 1, "overhang": "5'"},
    "HindIII": {"site": "AAGCTT", "cut_pos": 1, "overhang": "5'"},
    "NotI":    {"site": "GCGGCCGC", "cut_pos": 2, "overhang": "5'"},
    "XhoI":    {"site": "CTCGAG", "cut_pos": 1, "overhang": "5'"},
    "SalI":    {"site": "GTCGAC", "cut_pos": 1, "overhang": "5'"},
    "PstI":    {"site": "CTGCAG", "cut_pos": 5, "overhang": "3'"},
    "SmaI":    {"site": "CCCGGG", "cut_pos": 3, "overhang": "blunt"},
    "EcoRV":   {"site": "GATATC", "cut_pos": 3, "overhang": "blunt"},
    "HaeIII":  {"site": "GGCC",   "cut_pos": 2, "overhang": "blunt"},
    "AluI":    {"site": "AGCT",   "cut_pos": 2, "overhang": "blunt"},
    "TaqI":    {"site": "TCGA",   "cut_pos": 1, "overhang": "5'"},
}


def find_restriction_sites(
    sequence: str, enzyme_name: str
) -> list[dict]:
    """Find all cut sites for a given restriction enzyme.

    Args:
        sequence: DNA string.
        enzyme_name: Name of the restriction enzyme.

    Returns:
        List of site dicts with position, recognition sequence, cut points.
    """
    if enzyme_name not in RESTRICTION_ENZYMES:
        return []

    enzyme = RESTRICTION_ENZYMES[enzyme_name]
    site = enzyme["site"]
    cut_pos = enzyme["cut_pos"]
    seq = sequence.upper()

    sites = []
    start = 0
    while True:
        pos = seq.find(site, start)
        if pos == -1:
            break
        sites.append({
            "enzyme": enzyme_name,
            "position": pos,
            "site_sequence": seq[pos:pos + len(site)],
            "cut_position": pos + cut_pos,
            "overhang": enzyme["overhang"],
        })
        start = pos + 1

    return sites


def find_all_restriction_sites(
    sequence: str,
    enzymes: Optional[list[str]] = None,
) -> list[dict]:
    """Scan sequence for all restriction sites from multiple enzymes.

    Args:
        sequence: DNA string.
        enzymes: List of enzyme names (default: all in database).

    Returns:
        List of all found sites sorted by position.
    """
    if enzymes is None:
        enzymes = list(RESTRICTION_ENZYMES.keys())

    all_sites = []
    for enzyme in enzymes:
        all_sites.extend(find_restriction_sites(sequence, enzyme))

    all_sites.sort(key=lambda s: s["position"])
    return all_sites


def restriction_digest(
    sequence: str, enzyme_name: str
) -> list[dict]:
    """Simulate a restriction digest -- cut the sequence and return fragments.

    Args:
        sequence: DNA string.
        enzyme_name: Restriction enzyme to use.

    Returns:
        List of fragment dicts with start, end, length, sequence.
    """
    sites = find_restriction_sites(sequence, enzyme_name)
    cut_positions = [s["cut_position"] for s in sites]

    # Add start and end of sequence
    cut_positions = [0] + cut_positions + [len(sequence)]
    cut_positions = sorted(set(cut_positions))

    fragments = []
    for i in range(len(cut_positions) - 1):
        start = cut_positions[i]
        end = cut_positions[i + 1]
        frag_seq = sequence[start:end]
        fragments.append({
            "fragment_num": i + 1,
            "start": start,
            "end": end,
            "length": end - start,
            "sequence": frag_seq if len(frag_seq) <= 60 else frag_seq[:30] + "..." + frag_seq[-30:],
        })

    return fragments


def double_digest(
    sequence: str, enzyme1: str, enzyme2: str
) -> list[dict]:
    """Perform a double restriction digest with two enzymes.

    Args:
        sequence: DNA string.
        enzyme1: First enzyme name.
        enzyme2: Second enzyme name.

    Returns:
        List of fragment dicts from the double digest.
    """
    sites1 = find_restriction_sites(sequence, enzyme1)
    sites2 = find_restriction_sites(sequence, enzyme2)

    all_cuts = set()
    all_cuts.add(0)
    all_cuts.add(len(sequence))
    for s in sites1:
        all_cuts.add(s["cut_position"])
    for s in sites2:
        all_cuts.add(s["cut_position"])

    cut_positions = sorted(all_cuts)

    fragments = []
    for i in range(len(cut_positions) - 1):
        start = cut_positions[i]
        end = cut_positions[i + 1]
        fragments.append({
            "fragment_num": i + 1,
            "start": start,
            "end": end,
            "length": end - start,
        })

    return fragments


def restriction_map(
    sequence: str, enzymes: list[str]
) -> str:
    """Generate a text-based restriction map.

    Args:
        sequence: DNA string.
        enzymes: List of enzyme names.

    Returns:
        Multi-line string showing the restriction map.
    """
    all_sites = find_all_restriction_sites(sequence, enzymes)
    seq_len = len(sequence)

    lines = []
    lines.append(f"Restriction Map ({seq_len} bp)")
    lines.append("-" * 60)

    # Scale bar
    scale = min(60, seq_len)
    scale_line = ""
    for i in range(0, scale + 1, 10):
        pos = int(i / scale * seq_len)
        scale_line += f"{pos:<10}"
    lines.append(scale_line.rstrip())

    # Sequence line (abbreviated)
    seq_display = sequence[:60] + ("..." if seq_len > 60 else "")
    lines.append(seq_display)

    # Mark cut sites
    for site in all_sites:
        marker_pos = int(site["position"] / seq_len * scale) if seq_len > 0 else 0
        marker_pos = min(marker_pos, scale - 1)
        marker_line = " " * marker_pos + "|"
        label = f" {site['enzyme']} ({site['site_sequence']}) at pos {site['position']}"
        lines.append(marker_line + label)

    return "\n".join(lines)


if __name__ == "__main__":
    # Test sequence containing several restriction sites
    sequence = (
        "ATGCGA"
        "GAATTC"    # EcoRI site
        "TTTAAA"
        "GGATCC"    # BamHI site
        "CCCCCC"
        "AAGCTT"    # HindIII site
        "GGGGGG"
        "GAATTC"    # Another EcoRI site
        "AGCT"      # AluI site
        "TATATATA"
        "CCCGGG"    # SmaI site
        "AAATTT"
    )

    print("=== Restriction Enzyme Site Detection ===")
    print(f"Sequence: {sequence}")
    print(f"Length: {len(sequence)} bp\n")

    # --- Find sites for individual enzymes ---
    for enzyme in ["EcoRI", "BamHI", "HindIII", "AluI", "SmaI"]:
        sites = find_restriction_sites(sequence, enzyme)
        if sites:
            for s in sites:
                print(f"  {s['enzyme']:>8} at position {s['position']:>3}: "
                      f"{s['site_sequence']} (cut at {s['cut_position']}, {s['overhang']})")
        else:
            print(f"  {enzyme:>8}: no sites found")

    # --- Find all sites ---
    print("\n=== All Restriction Sites ===")
    all_sites = find_all_restriction_sites(sequence)
    print(f"Total sites found: {len(all_sites)}")
    for s in all_sites:
        print(f"  pos {s['position']:>3}: {s['enzyme']:>8} ({s['site_sequence']})")

    # --- Restriction digest (EcoRI) ---
    print("\n=== EcoRI Digest ===")
    fragments = restriction_digest(sequence, "EcoRI")
    print(f"Number of fragments: {len(fragments)}")
    for frag in fragments:
        print(f"  Fragment {frag['fragment_num']}: {frag['start']}-{frag['end']} "
              f"({frag['length']} bp)")

    # --- Double digest ---
    print("\n=== Double Digest: EcoRI + BamHI ===")
    dd_fragments = double_digest(sequence, "EcoRI", "BamHI")
    print(f"Number of fragments: {len(dd_fragments)}")
    sizes = sorted([f["length"] for f in dd_fragments], reverse=True)
    print(f"Fragment sizes (bp): {sizes}")

    # --- Restriction map ---
    print(f"\n=== Restriction Map ===")
    rmap = restriction_map(sequence, ["EcoRI", "BamHI", "HindIII", "SmaI"])
    print(rmap)
