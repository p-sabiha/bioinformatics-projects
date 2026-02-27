"""
Problem 107: Predict Simple Promoters Using Consensus Motifs

Promoters are DNA regions upstream of genes where RNA polymerase binds.
Key motifs in prokaryotic and eukaryotic promoters:

Prokaryotic:
  - -35 box: TTGACA (consensus)
  - -10 box (Pribnow box): TATAAT (consensus)

Eukaryotic:
  - TATA box: TATAAA (around -25 to -30)
  - CAAT box: CCAAT (around -75)
  - GC box: GGGCGG (variable position)

This program scans DNA for these motifs with mismatch tolerance.
"""

from typing import Optional


# Promoter motif definitions
PROMOTER_MOTIFS = {
    "TATA_box": {
        "consensus": "TATAAA",
        "type": "eukaryotic",
        "typical_position": (-30, -25),
        "max_mismatches": 1,
    },
    "CAAT_box": {
        "consensus": "CCAAT",
        "type": "eukaryotic",
        "typical_position": (-80, -70),
        "max_mismatches": 1,
    },
    "GC_box": {
        "consensus": "GGGCGG",
        "type": "eukaryotic",
        "typical_position": (-110, -40),
        "max_mismatches": 1,
    },
    "minus35_box": {
        "consensus": "TTGACA",
        "type": "prokaryotic",
        "typical_position": (-35, -35),
        "max_mismatches": 2,
    },
    "minus10_box": {
        "consensus": "TATAAT",
        "type": "prokaryotic",
        "typical_position": (-12, -10),
        "max_mismatches": 1,
    },
}


def hamming_distance(s1: str, s2: str) -> int:
    """Calculate Hamming distance between two equal-length strings.

    Args:
        s1: First string.
        s2: Second string.

    Returns:
        Number of positions where characters differ.
    """
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))


def find_motif(
    sequence: str,
    motif: str,
    max_mismatches: int = 0,
) -> list[tuple[int, str, int]]:
    """Find all occurrences of a motif with allowed mismatches.

    Args:
        sequence: DNA string.
        motif: Consensus motif to search for.
        max_mismatches: Maximum allowed mismatches.

    Returns:
        List of (position, matched_sequence, mismatches) tuples.
    """
    seq = sequence.upper()
    motif = motif.upper()
    hits = []

    for i in range(len(seq) - len(motif) + 1):
        candidate = seq[i:i + len(motif)]
        dist = hamming_distance(candidate, motif)
        if dist <= max_mismatches:
            hits.append((i, candidate, dist))

    return hits


def predict_promoter_regions(
    sequence: str,
    promoter_type: str = "eukaryotic",
) -> list[dict]:
    """Predict promoter regions by finding known motifs.

    Args:
        sequence: DNA string.
        promoter_type: 'eukaryotic' or 'prokaryotic'.

    Returns:
        List of predicted promoter dicts with motifs found and confidence.
    """
    seq = sequence.upper()
    relevant_motifs = {
        name: info for name, info in PROMOTER_MOTIFS.items()
        if info["type"] == promoter_type
    }

    # Find all motif occurrences
    motif_hits: dict[str, list[tuple[int, str, int]]] = {}
    for name, info in relevant_motifs.items():
        hits = find_motif(seq, info["consensus"], info["max_mismatches"])
        if hits:
            motif_hits[name] = hits

    # For eukaryotic: look for TATA box + at least one other element
    # For prokaryotic: look for -35 and -10 boxes with correct spacing
    promoters = []

    if promoter_type == "eukaryotic":
        tata_hits = motif_hits.get("TATA_box", [])
        for pos, matched, mismatches in tata_hits:
            motifs_found = [{"name": "TATA_box", "position": pos,
                             "matched": matched, "mismatches": mismatches}]

            # Look for CAAT box upstream of TATA box
            for caat_pos, caat_matched, caat_mm in motif_hits.get("CAAT_box", []):
                if 20 < pos - caat_pos < 70:
                    motifs_found.append({"name": "CAAT_box", "position": caat_pos,
                                         "matched": caat_matched, "mismatches": caat_mm})

            confidence = "high" if len(motifs_found) >= 2 else "low"
            promoters.append({
                "tss_estimate": pos + 25,  # ~25 bp downstream of TATA
                "motifs": motifs_found,
                "confidence": confidence,
                "type": "eukaryotic",
            })

    elif promoter_type == "prokaryotic":
        m35_hits = motif_hits.get("minus35_box", [])
        m10_hits = motif_hits.get("minus10_box", [])

        for pos35, matched35, mm35 in m35_hits:
            for pos10, matched10, mm10 in m10_hits:
                spacing = pos10 - pos35
                # Correct spacing is typically 15-21 bp
                if 15 <= spacing <= 21:
                    promoters.append({
                        "tss_estimate": pos10 + 10,
                        "motifs": [
                            {"name": "minus35_box", "position": pos35,
                             "matched": matched35, "mismatches": mm35},
                            {"name": "minus10_box", "position": pos10,
                             "matched": matched10, "mismatches": mm10},
                        ],
                        "spacing": spacing,
                        "confidence": "high" if spacing == 17 else "medium",
                        "type": "prokaryotic",
                    })

    return promoters


def score_promoter(promoter: dict) -> float:
    """Score a predicted promoter based on motif quality.

    Args:
        promoter: Promoter dict from predict_promoter_regions.

    Returns:
        Score between 0.0 and 1.0.
    """
    score = 0.0
    total_weight = 0.0

    for motif in promoter["motifs"]:
        name = motif["name"]
        mm = motif["mismatches"]
        consensus_len = len(PROMOTER_MOTIFS[name]["consensus"])

        weight = 1.0
        if name in ("TATA_box", "minus10_box"):
            weight = 2.0  # These are more important

        match_score = (consensus_len - mm) / consensus_len
        score += match_score * weight
        total_weight += weight

    if promoter.get("spacing") == 17:
        score += 0.5
        total_weight += 0.5

    return score / total_weight if total_weight > 0 else 0.0


if __name__ == "__main__":
    # --- Eukaryotic promoter detection ---
    print("=== Eukaryotic Promoter Prediction ===")
    euk_seq = (
        "AAAAAA"
        "GGGCGG"     # GC box
        "TTTTTTTTTT"
        "CCAAT"       # CAAT box
        "AAAAAAAAAAAA"
        "TATAAA"      # TATA box (perfect)
        "GGGGGGGGGGGGGGGGGGGGGGGGG"
        "ATGCGATCGATCG"  # Coding sequence would start nearby
    )
    print(f"Sequence: {euk_seq}")
    print(f"Length: {len(euk_seq)} bp\n")

    promoters = predict_promoter_regions(euk_seq, "eukaryotic")
    print(f"Predicted promoters: {len(promoters)}")
    for p in promoters:
        score = score_promoter(p)
        print(f"\n  Estimated TSS: position {p['tss_estimate']}")
        print(f"  Confidence: {p['confidence']}")
        print(f"  Score: {score:.3f}")
        for m in p["motifs"]:
            print(f"    {m['name']:>15} at pos {m['position']}: "
                  f"'{m['matched']}' ({m['mismatches']} mismatches)")

    # --- Prokaryotic promoter detection ---
    print("\n=== Prokaryotic Promoter Prediction ===")
    prok_seq = (
        "AAAAAAAAA"
        "TTGACA"         # -35 box (perfect)
        "AAAAAAAAAAAAAAAAA"  # 17 bp spacer
        "TATAAT"         # -10 box (perfect)
        "AAAAAAAAAA"
        "ATGCGATCG"      # CDS start
    )
    print(f"Sequence: {prok_seq}")

    promoters = predict_promoter_regions(prok_seq, "prokaryotic")
    print(f"\nPredicted promoters: {len(promoters)}")
    for p in promoters:
        score = score_promoter(p)
        print(f"\n  Estimated TSS: position {p['tss_estimate']}")
        print(f"  Spacing: {p['spacing']} bp (optimal = 17)")
        print(f"  Confidence: {p['confidence']}")
        print(f"  Score: {score:.3f}")
        for m in p["motifs"]:
            print(f"    {m['name']:>15} at pos {m['position']}: "
                  f"'{m['matched']}' ({m['mismatches']} mismatches)")

    # --- Motif scanning ---
    print("\n=== Individual Motif Scan ===")
    test_seq = "AATATAATGCTATAAAGCTTATAATTTGACAGC"
    for motif_name, info in PROMOTER_MOTIFS.items():
        hits = find_motif(test_seq, info["consensus"], info["max_mismatches"])
        if hits:
            for pos, matched, mm in hits:
                print(f"  {motif_name:>15}: '{matched}' at pos {pos} ({mm} mismatches)")
