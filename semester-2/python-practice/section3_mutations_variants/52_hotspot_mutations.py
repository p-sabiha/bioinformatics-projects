"""
Problem 52: Detect Hotspot Mutations (Positions with Recurrent Mutations)

Biological Context:
    Mutation hotspots are specific genomic positions that are mutated at a
    significantly higher frequency than expected by chance. They arise due to:

    1. Sequence context effects (e.g., CpG dinucleotides are prone to C>T
       transitions due to spontaneous deamination of methylated cytosine)
    2. Driver mutations in cancer (e.g., BRAF V600E, KRAS G12/G13, TP53 R175H)
    3. Structural features that increase susceptibility to damage

    Identifying hotspots is critical for:
      - Cancer gene discovery (recurrently mutated positions suggest driver genes)
      - Designing targeted sequencing panels
      - Distinguishing drivers from passengers in tumor genomes

Task:
    Given a list of mutations from multiple samples, identify positions that
    are recurrently mutated (i.e., mutated in >= threshold number of samples).
"""


def find_hotspots(
    mutations: list[dict],
    min_recurrence: int = 2,
) -> list[dict]:
    """
    Find recurrently mutated positions (hotspots).

    A position is a hotspot if it is mutated in >= min_recurrence samples.

    Args:
        mutations: List of mutation dicts with 'chr', 'pos', 'sample' keys.
        min_recurrence: Minimum number of samples with a mutation at the
                        same position to call it a hotspot.

    Returns:
        List of hotspot dicts with position info and recurrence count.
    """
    # Group by position (chr:pos)
    position_samples: dict[str, set[str]] = {}
    position_mutations: dict[str, list[dict]] = {}

    for mut in mutations:
        key = f"{mut['chr']}:{mut['pos']}"
        if key not in position_samples:
            position_samples[key] = set()
            position_mutations[key] = []
        position_samples[key].add(mut["sample"])
        position_mutations[key].append(mut)

    # Filter for recurrent positions
    hotspots = []
    for key, samples in position_samples.items():
        if len(samples) >= min_recurrence:
            chrom, pos = key.split(":")
            # Collect the different allele changes at this position
            allele_changes = set()
            for m in position_mutations[key]:
                allele_changes.add(f"{m.get('ref', '?')}>{m.get('alt', '?')}")

            hotspots.append({
                "chr": chrom,
                "pos": int(pos),
                "recurrence": len(samples),
                "samples": sorted(samples),
                "allele_changes": sorted(allele_changes),
                "gene": position_mutations[key][0].get("gene", "Unknown"),
            })

    # Sort by recurrence (most recurrent first)
    hotspots.sort(key=lambda x: x["recurrence"], reverse=True)
    return hotspots


if __name__ == "__main__":
    # --- Sample mutation data from 10 tumor samples ---
    # Simulates data from a cancer genomics cohort
    mutations = [
        # BRAF V600E hotspot - mutated in many samples
        {"chr": "chr7", "pos": 140753336, "ref": "A", "alt": "T", "gene": "BRAF",
         "sample": "Tumor_01"},
        {"chr": "chr7", "pos": 140753336, "ref": "A", "alt": "T", "gene": "BRAF",
         "sample": "Tumor_02"},
        {"chr": "chr7", "pos": 140753336, "ref": "A", "alt": "T", "gene": "BRAF",
         "sample": "Tumor_05"},
        {"chr": "chr7", "pos": 140753336, "ref": "A", "alt": "T", "gene": "BRAF",
         "sample": "Tumor_07"},
        {"chr": "chr7", "pos": 140753336, "ref": "A", "alt": "T", "gene": "BRAF",
         "sample": "Tumor_09"},

        # KRAS G12 hotspot
        {"chr": "chr12", "pos": 25398284, "ref": "C", "alt": "A", "gene": "KRAS",
         "sample": "Tumor_01"},
        {"chr": "chr12", "pos": 25398284, "ref": "C", "alt": "T", "gene": "KRAS",
         "sample": "Tumor_03"},
        {"chr": "chr12", "pos": 25398284, "ref": "C", "alt": "A", "gene": "KRAS",
         "sample": "Tumor_06"},

        # TP53 R175H
        {"chr": "chr17", "pos": 7578406, "ref": "G", "alt": "A", "gene": "TP53",
         "sample": "Tumor_02"},
        {"chr": "chr17", "pos": 7578406, "ref": "G", "alt": "A", "gene": "TP53",
         "sample": "Tumor_04"},
        {"chr": "chr17", "pos": 7578406, "ref": "G", "alt": "A", "gene": "TP53",
         "sample": "Tumor_08"},
        {"chr": "chr17", "pos": 7578406, "ref": "G", "alt": "T", "gene": "TP53",
         "sample": "Tumor_10"},

        # Non-recurrent (passenger) mutations
        {"chr": "chr1", "pos": 50000, "ref": "A", "alt": "G", "gene": "GENE_X",
         "sample": "Tumor_01"},
        {"chr": "chr2", "pos": 60000, "ref": "C", "alt": "T", "gene": "GENE_Y",
         "sample": "Tumor_03"},
        {"chr": "chr5", "pos": 70000, "ref": "G", "alt": "A", "gene": "GENE_Z",
         "sample": "Tumor_05"},
        {"chr": "chr8", "pos": 80000, "ref": "T", "alt": "C", "gene": "GENE_W",
         "sample": "Tumor_07"},

        # One position mutated in exactly 2 samples
        {"chr": "chr3", "pos": 45000, "ref": "A", "alt": "G", "gene": "GENE_Q",
         "sample": "Tumor_02"},
        {"chr": "chr3", "pos": 45000, "ref": "A", "alt": "G", "gene": "GENE_Q",
         "sample": "Tumor_06"},
    ]

    all_samples = sorted(set(m["sample"] for m in mutations))
    print(f"Total mutations: {len(mutations)}")
    print(f"Total samples:   {len(all_samples)}")
    print(f"Samples: {', '.join(all_samples)}\n")

    # Find hotspots (recurrence >= 2)
    hotspots = find_hotspots(mutations, min_recurrence=2)

    print(f"Hotspot positions (mutated in >= 2 samples): {len(hotspots)}\n")
    print(f"{'Gene':8s}  {'Position':>20s}  {'Recurrence':>11s}  "
          f"{'Alleles':15s}  Samples")
    print("-" * 85)
    for hs in hotspots:
        alleles = ", ".join(hs["allele_changes"])
        samples = ", ".join(hs["samples"])
        print(f"{hs['gene']:8s}  {hs['chr']}:{hs['pos']:<10d}  "
              f"{hs['recurrence']:>5d}/{len(all_samples):<5d}  "
              f"{alleles:15s}  {samples}")

    # Highlight top hotspots
    print("\n--- Top Hotspots (>= 3 samples) ---")
    top = [h for h in hotspots if h["recurrence"] >= 3]
    for hs in top:
        pct = 100 * hs["recurrence"] / len(all_samples)
        print(f"  {hs['gene']} {hs['chr']}:{hs['pos']} - "
              f"mutated in {hs['recurrence']}/{len(all_samples)} "
              f"({pct:.0f}%) samples")
