"""
Problem 48: Find Common vs Unique Variants Between Multiple Samples

Biological Context:
    In population or cohort studies, researchers often compare variants across
    many samples to identify:
      - Common variants: present in most/all samples (likely germline or
        population polymorphisms)
      - Private variants: unique to a single sample (potential de novo or
        rare pathogenic mutations)
      - Shared subsets: variants shared by specific groups (e.g., affected
        family members but not unaffected ones)

    This is different from Problem 47 (2-sample comparison) because here
    we handle N samples simultaneously and compute overlap statistics.

Task:
    Given variant lists from multiple samples, categorize variants by how
    many samples they appear in and identify common vs private variants.
"""


def variant_key(variant: dict) -> str:
    """Create a unique key for a variant: CHROM:POS:REF:ALT."""
    return f"{variant['chr']}:{variant['pos']}:{variant['ref']}:{variant['alt']}"


def analyze_variant_overlap(
    samples: dict[str, list[dict]]
) -> dict:
    """
    Analyze variant overlap across multiple samples.

    Args:
        samples: Dict mapping sample name to its list of variant dicts.

    Returns:
        Dict with keys:
            - 'variant_counts': dict mapping variant key to count of samples
            - 'variant_samples': dict mapping variant key to set of sample names
            - 'all_variants': set of all unique variant keys
            - 'common': variants present in ALL samples
            - 'private': dict mapping sample name to its private variants
    """
    variant_samples: dict[str, set[str]] = {}
    variant_data: dict[str, dict] = {}  # key -> first occurrence of variant dict

    for sample_name, variants in samples.items():
        for var in variants:
            key = variant_key(var)
            if key not in variant_samples:
                variant_samples[key] = set()
                variant_data[key] = var
            variant_samples[key].add(sample_name)

    n_samples = len(samples)
    variant_counts = {k: len(v) for k, v in variant_samples.items()}

    # Common to ALL samples
    common = {k for k, count in variant_counts.items() if count == n_samples}

    # Private (unique to exactly one sample)
    private: dict[str, list[str]] = {name: [] for name in samples}
    for key, sample_set in variant_samples.items():
        if len(sample_set) == 1:
            sample_name = next(iter(sample_set))
            private[sample_name].append(key)

    return {
        "variant_counts": variant_counts,
        "variant_samples": variant_samples,
        "variant_data": variant_data,
        "all_variants": set(variant_samples.keys()),
        "common": common,
        "private": private,
        "n_samples": n_samples,
    }


if __name__ == "__main__":
    # --- Sample data: 4 samples from a family study ---
    samples = {
        "Father": [
            {"chr": "chr1", "pos": 1000, "ref": "A", "alt": "G"},
            {"chr": "chr1", "pos": 2000, "ref": "C", "alt": "T"},
            {"chr": "chr2", "pos": 3000, "ref": "G", "alt": "A"},
            {"chr": "chr3", "pos": 4000, "ref": "T", "alt": "C"},
            {"chr": "chr5", "pos": 5000, "ref": "A", "alt": "T"},
        ],
        "Mother": [
            {"chr": "chr1", "pos": 1000, "ref": "A", "alt": "G"},
            {"chr": "chr1", "pos": 2000, "ref": "C", "alt": "T"},
            {"chr": "chr2", "pos": 3500, "ref": "T", "alt": "G"},
            {"chr": "chr4", "pos": 6000, "ref": "C", "alt": "A"},
            {"chr": "chr5", "pos": 5000, "ref": "A", "alt": "T"},
        ],
        "Child_Affected": [
            {"chr": "chr1", "pos": 1000, "ref": "A", "alt": "G"},
            {"chr": "chr1", "pos": 2000, "ref": "C", "alt": "T"},
            {"chr": "chr2", "pos": 3000, "ref": "G", "alt": "A"},  # from father
            {"chr": "chr4", "pos": 6000, "ref": "C", "alt": "A"},  # from mother
            {"chr": "chr5", "pos": 5000, "ref": "A", "alt": "T"},
            {"chr": "chr7", "pos": 7000, "ref": "G", "alt": "T"},  # de novo!
        ],
        "Child_Unaffected": [
            {"chr": "chr1", "pos": 1000, "ref": "A", "alt": "G"},
            {"chr": "chr1", "pos": 2000, "ref": "C", "alt": "T"},
            {"chr": "chr2", "pos": 3500, "ref": "T", "alt": "G"},  # from mother
            {"chr": "chr3", "pos": 4000, "ref": "T", "alt": "C"},  # from father
            {"chr": "chr5", "pos": 5000, "ref": "A", "alt": "T"},
        ],
    }

    print("=== Multi-Sample Variant Overlap Analysis ===\n")
    for name, variants in samples.items():
        print(f"  {name}: {len(variants)} variants")

    result = analyze_variant_overlap(samples)

    print(f"\nTotal unique variants across all samples: {len(result['all_variants'])}")

    # Common variants (present in ALL samples)
    print(f"\nCommon to ALL {result['n_samples']} samples "
          f"({len(result['common'])} variants):")
    for key in sorted(result["common"]):
        print(f"  {key}")

    # Private variants per sample
    print(f"\nPrivate variants (unique to one sample):")
    for sample_name, private_keys in result["private"].items():
        print(f"\n  {sample_name} ({len(private_keys)} private):")
        for key in sorted(private_keys):
            print(f"    {key}")

    # Variant sharing matrix
    print(f"\n--- Variant count by number of samples sharing ---")
    from collections import Counter
    sharing_dist = Counter(result["variant_counts"].values())
    for n_shared in sorted(sharing_dist.keys()):
        count = sharing_dist[n_shared]
        bar = "#" * count
        label = "sample" if n_shared == 1 else "samples"
        print(f"  Shared by {n_shared} {label}: {count} variants  {bar}")

    # Highlight: de novo candidate in affected child
    affected_private = result["private"].get("Child_Affected", [])
    if affected_private:
        print(f"\n*** De novo candidate(s) in affected child: ***")
        for key in affected_private:
            print(f"  {key}")
