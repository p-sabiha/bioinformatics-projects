"""
Problem 116: Perform TPM Normalization from Raw Read Counts

TPM (Transcripts Per Million) is a standard normalization method
for RNA-seq data that accounts for:
  1. Gene length (longer genes get more reads by chance)
  2. Sequencing depth (more reads = higher counts overall)

TPM formula:
  1. Divide each gene's count by its length (in kb) -> RPK
  2. Sum all RPK values -> per_million_scaling_factor
  3. Divide each RPK by the scaling factor * 1e-6 -> TPM

TPM values sum to 1,000,000 across all genes in each sample,
making samples directly comparable.
"""


def calculate_rpk(
    counts: dict[str, int],
    gene_lengths: dict[str, int],
) -> dict[str, float]:
    """Calculate Reads Per Kilobase (RPK) for each gene.

    RPK = count / (gene_length_in_kb)

    Args:
        counts: Gene -> raw read count.
        gene_lengths: Gene -> length in base pairs.

    Returns:
        Gene -> RPK value.
    """
    rpk = {}
    for gene, count in counts.items():
        length_kb = gene_lengths.get(gene, 1000) / 1000.0
        if length_kb > 0:
            rpk[gene] = count / length_kb
    return rpk


def calculate_tpm(
    counts: dict[str, int],
    gene_lengths: dict[str, int],
) -> dict[str, float]:
    """Calculate TPM (Transcripts Per Million) from raw counts.

    Args:
        counts: Gene -> raw read count.
        gene_lengths: Gene -> length in base pairs.

    Returns:
        Gene -> TPM value. Values sum to 1,000,000.
    """
    # Step 1: Calculate RPK
    rpk = calculate_rpk(counts, gene_lengths)

    # Step 2: Sum all RPK to get scaling factor
    total_rpk = sum(rpk.values())
    if total_rpk == 0:
        return {gene: 0.0 for gene in counts}

    # Step 3: Scale to per million
    scaling_factor = total_rpk / 1_000_000
    tpm = {gene: rpk_val / scaling_factor for gene, rpk_val in rpk.items()}
    return tpm


def calculate_rpkm(
    counts: dict[str, int],
    gene_lengths: dict[str, int],
    total_reads: int = 0,
) -> dict[str, float]:
    """Calculate RPKM (Reads Per Kilobase per Million mapped reads).

    RPKM = (count * 1e9) / (total_reads * gene_length)

    Note: RPKM is an older method; TPM is preferred because RPKM
    values don't sum to a constant across samples.

    Args:
        counts: Gene -> raw count.
        gene_lengths: Gene -> length in bp.
        total_reads: Total mapped reads (if 0, computed from counts).

    Returns:
        Gene -> RPKM value.
    """
    if total_reads == 0:
        total_reads = sum(counts.values())
    if total_reads == 0:
        return {gene: 0.0 for gene in counts}

    rpkm = {}
    for gene, count in counts.items():
        length = gene_lengths.get(gene, 1000)
        if length > 0:
            rpkm[gene] = (count * 1e9) / (total_reads * length)
    return rpkm


def normalize_multiple_samples(
    sample_counts: dict[str, dict[str, int]],
    gene_lengths: dict[str, int],
) -> dict[str, dict[str, float]]:
    """Normalize multiple samples to TPM.

    Args:
        sample_counts: Sample -> {gene: count}.
        gene_lengths: Gene -> length in bp.

    Returns:
        Sample -> {gene: TPM}.
    """
    return {
        sample: calculate_tpm(counts, gene_lengths)
        for sample, counts in sample_counts.items()
    }


def compare_expression(
    tpm_data: dict[str, dict[str, float]],
    gene: str,
) -> dict[str, float]:
    """Compare expression of one gene across all samples.

    Args:
        tpm_data: Sample -> {gene: TPM}.
        gene: Gene to compare.

    Returns:
        Sample -> TPM for that gene.
    """
    return {
        sample: genes.get(gene, 0.0)
        for sample, genes in tpm_data.items()
    }


def fold_change(
    tpm_condition1: dict[str, float],
    tpm_condition2: dict[str, float],
    pseudocount: float = 1.0,
) -> dict[str, float]:
    """Calculate fold change between two conditions.

    Fold change = TPM_condition2 / TPM_condition1 for each gene.

    Args:
        tpm_condition1: Gene -> TPM in condition 1 (baseline).
        tpm_condition2: Gene -> TPM in condition 2 (treatment).
        pseudocount: Added to avoid division by zero.

    Returns:
        Gene -> fold change value.
    """
    all_genes = set(tpm_condition1.keys()) | set(tpm_condition2.keys())
    fc = {}
    for gene in all_genes:
        val1 = tpm_condition1.get(gene, 0) + pseudocount
        val2 = tpm_condition2.get(gene, 0) + pseudocount
        fc[gene] = val2 / val1
    return fc


def log2_fold_change(
    tpm_condition1: dict[str, float],
    tpm_condition2: dict[str, float],
    pseudocount: float = 1.0,
) -> dict[str, float]:
    """Calculate log2 fold change.

    Args:
        tpm_condition1: Baseline TPM.
        tpm_condition2: Treatment TPM.
        pseudocount: Added to avoid log(0).

    Returns:
        Gene -> log2(fold_change).
    """
    import math
    fc = fold_change(tpm_condition1, tpm_condition2, pseudocount)
    return {gene: math.log2(val) for gene, val in fc.items()}


if __name__ == "__main__":
    # Gene lengths (in base pairs)
    gene_lengths = {
        "TP53": 2629,
        "BRCA1": 7088,
        "EGFR": 6068,
        "MYC": 5192,
        "GAPDH": 1310,
        "ACTB": 1852,
        "KRAS": 5764,
        "PTEN": 9027,
    }

    # Raw read counts from three samples
    sample_counts = {
        "Tumor_1": {
            "TP53": 500, "BRCA1": 1200, "EGFR": 3000,
            "MYC": 8000, "GAPDH": 5000, "ACTB": 4500,
            "KRAS": 600, "PTEN": 200,
        },
        "Tumor_2": {
            "TP53": 450, "BRCA1": 1100, "EGFR": 2800,
            "MYC": 7500, "GAPDH": 4800, "ACTB": 4200,
            "KRAS": 550, "PTEN": 180,
        },
        "Normal_1": {
            "TP53": 300, "BRCA1": 800, "EGFR": 500,
            "MYC": 1200, "GAPDH": 5200, "ACTB": 4800,
            "KRAS": 400, "PTEN": 900,
        },
    }

    # --- TPM normalization ---
    print("=== TPM Normalization ===\n")
    tpm_data = normalize_multiple_samples(sample_counts, gene_lengths)

    # Verify TPM sums to 1M
    for sample, tpm_values in tpm_data.items():
        total = sum(tpm_values.values())
        print(f"{sample}: TPM sum = {total:,.0f}")

    # Display TPM table
    print(f"\n{'Gene':>8}", end="")
    for sample in sample_counts:
        print(f"  {sample:>12}", end="")
    print()
    print("-" * 50)

    for gene in gene_lengths:
        print(f"{gene:>8}", end="")
        for sample in sample_counts:
            tpm = tpm_data[sample].get(gene, 0)
            print(f"  {tpm:>12.1f}", end="")
        print()

    # --- RPKM comparison ---
    print("\n=== TPM vs RPKM (Tumor_1) ===")
    tpm_t1 = tpm_data["Tumor_1"]
    rpkm_t1 = calculate_rpkm(sample_counts["Tumor_1"], gene_lengths)
    print(f"{'Gene':>8} {'TPM':>12} {'RPKM':>12}")
    for gene in gene_lengths:
        print(f"{gene:>8} {tpm_t1.get(gene, 0):>12.1f} {rpkm_t1.get(gene, 0):>12.1f}")
    print(f"{'SUM':>8} {sum(tpm_t1.values()):>12.0f} {sum(rpkm_t1.values()):>12.0f}")

    # --- Fold change analysis ---
    print("\n=== Log2 Fold Change (Tumor_1 vs Normal_1) ===")
    log2fc = log2_fold_change(tpm_data["Normal_1"], tpm_data["Tumor_1"])
    print(f"{'Gene':>8} {'log2FC':>8} {'Direction':>12}")
    for gene, lfc in sorted(log2fc.items(), key=lambda x: abs(x[1]), reverse=True):
        direction = "UP" if lfc > 0.5 else ("DOWN" if lfc < -0.5 else "unchanged")
        bar = "+" * int(max(lfc, 0) * 3) + "-" * int(max(-lfc, 0) * 3)
        print(f"{gene:>8} {lfc:>+8.2f} {direction:>12}  {bar}")

    # --- Cross-sample gene comparison ---
    print("\n=== EGFR Expression Across Samples ===")
    egfr_expr = compare_expression(tpm_data, "EGFR")
    for sample, tpm in egfr_expr.items():
        print(f"  {sample}: {tpm:.1f} TPM")
