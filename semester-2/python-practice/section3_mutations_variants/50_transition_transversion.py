"""
Problem 50: Detect Transition vs Transversion Mutations

Biological Context:
    Point mutations (SNPs) are classified into two categories based on the
    chemical nature of the base change:

    TRANSITIONS (Ti): Purine <-> Purine or Pyrimidine <-> Pyrimidine
      - A <-> G  (both purines)
      - C <-> T  (both pyrimidines)

    TRANSVERSIONS (Tv): Purine <-> Pyrimidine
      - A <-> C, A <-> T, G <-> C, G <-> T

    There are 4 possible transitions and 8 possible transversions, so by
    chance alone we'd expect a Ti/Tv ratio of 0.5. However, in real genomes
    transitions are much more common (Ti/Tv ~ 2.0-2.1 for whole-genome,
    ~2.8-3.0 for exome/coding regions). This is because:
      - Spontaneous deamination of cytosine produces uracil (read as thymine)
      - Transitions cause less structural disruption to the DNA helix

    The Ti/Tv ratio is used as a QUALITY METRIC: a ratio significantly below
    expected suggests high false-positive rate in variant calling.

Task:
    Classify each SNP as transition or transversion and compute the Ti/Tv ratio.
"""


# Base classifications
PURINES = {"A", "G"}
PYRIMIDINES = {"C", "T"}


def classify_mutation(ref: str, alt: str) -> str:
    """
    Classify a single nucleotide substitution as transition or transversion.

    Args:
        ref: Reference base (A, T, C, or G).
        alt: Alternate base (A, T, C, or G).

    Returns:
        'transition', 'transversion', or 'invalid' if not a valid SNP.
    """
    ref = ref.upper()
    alt = alt.upper()

    valid_bases = {"A", "T", "C", "G"}
    if ref not in valid_bases or alt not in valid_bases:
        return "invalid"
    if ref == alt:
        return "invalid"

    # Both purines or both pyrimidines -> transition
    if (ref in PURINES and alt in PURINES) or \
       (ref in PYRIMIDINES and alt in PYRIMIDINES):
        return "transition"
    else:
        return "transversion"


def compute_titv_ratio(variants: list[dict]) -> dict:
    """
    Compute transition/transversion statistics for a set of SNP variants.

    Args:
        variants: List of variant dicts with 'ref' and 'alt' keys
                  (single-base substitutions only).

    Returns:
        Dict with keys:
            - 'transitions': count
            - 'transversions': count
            - 'titv_ratio': Ti/Tv ratio (or None if Tv=0)
            - 'details': list of per-variant classification
    """
    ti_count = 0
    tv_count = 0
    details = []

    for var in variants:
        ref = var["ref"]
        alt = var["alt"]

        # Skip InDels (ref or alt longer than 1 base)
        if len(ref) != 1 or len(alt) != 1:
            details.append({"variant": var, "class": "indel_skipped"})
            continue

        mutation_class = classify_mutation(ref, alt)
        if mutation_class == "transition":
            ti_count += 1
        elif mutation_class == "transversion":
            tv_count += 1

        details.append({"variant": var, "class": mutation_class})

    ratio = ti_count / tv_count if tv_count > 0 else None

    return {
        "transitions": ti_count,
        "transversions": tv_count,
        "titv_ratio": ratio,
        "details": details,
    }


if __name__ == "__main__":
    # --- Show all possible single-base substitutions ---
    print("=== All possible base substitutions ===\n")
    bases = ["A", "T", "C", "G"]
    for ref in bases:
        for alt in bases:
            if ref != alt:
                cls = classify_mutation(ref, alt)
                label = "Ti" if cls == "transition" else "Tv"
                print(f"  {ref} -> {alt}  :  {cls:14s}  ({label})")
    print()

    # --- Sample variant data ---
    variants = [
        {"chr": "chr1", "pos": 10000, "ref": "A", "alt": "G"},  # Ti (purine->purine)
        {"chr": "chr1", "pos": 20000, "ref": "C", "alt": "T"},  # Ti (pyr->pyr)
        {"chr": "chr2", "pos": 30000, "ref": "G", "alt": "A"},  # Ti
        {"chr": "chr2", "pos": 35000, "ref": "T", "alt": "C"},  # Ti
        {"chr": "chr3", "pos": 40000, "ref": "A", "alt": "C"},  # Tv (purine->pyr)
        {"chr": "chr5", "pos": 50000, "ref": "G", "alt": "T"},  # Tv
        {"chr": "chr7", "pos": 60000, "ref": "C", "alt": "A"},  # Tv
        {"chr": "chr10", "pos": 70000, "ref": "A", "alt": "G"}, # Ti
        {"chr": "chr12", "pos": 80000, "ref": "T", "alt": "A"}, # Tv
        {"chr": "chr15", "pos": 90000, "ref": "G", "alt": "A"}, # Ti
        {"chr": "chr17", "pos": 95000, "ref": "C", "alt": "T"}, # Ti
        {"chr": "chr20", "pos": 99000, "ref": "AT", "alt": "A"},# InDel (skipped)
    ]

    print("=== Ti/Tv Analysis ===\n")
    result = compute_titv_ratio(variants)

    print("Per-variant classification:")
    print("-" * 60)
    for detail in result["details"]:
        var = detail["variant"]
        cls = detail["class"]
        if cls == "indel_skipped":
            marker = "  [INDEL - skipped]"
        elif cls == "transition":
            marker = "  [Ti]"
        else:
            marker = "  [Tv]"
        print(f"  {var['chr']:6s}:{var['pos']:<8d}  "
              f"{var['ref']}>{var['alt']:3s}{marker}")

    print(f"\n--- Summary ---")
    print(f"  Transitions (Ti):   {result['transitions']}")
    print(f"  Transversions (Tv): {result['transversions']}")
    if result["titv_ratio"] is not None:
        print(f"  Ti/Tv ratio:        {result['titv_ratio']:.2f}")
        # Quality assessment
        if result["titv_ratio"] > 1.8:
            print(f"  Quality:            GOOD (expected ~2.0 for WGS)")
        elif result["titv_ratio"] > 1.0:
            print(f"  Quality:            ACCEPTABLE (slightly below expected)")
        else:
            print(f"  Quality:            SUSPICIOUS (too low, check for artifacts)")
    else:
        print(f"  Ti/Tv ratio:        N/A (no transversions)")
