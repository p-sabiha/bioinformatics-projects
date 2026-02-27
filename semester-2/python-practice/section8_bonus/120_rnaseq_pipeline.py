"""
Problem 120: Build a Mini RNA-seq Analysis Pipeline

A complete RNA-seq analysis workflow (simplified/conceptual):
  1. Quality control of raw reads
  2. Alignment to reference (simulated)
  3. Read counting per gene
  4. Normalization (TPM)
  5. Differential expression analysis
  6. Functional summary / report

This is the capstone problem -- it ties together concepts from
many previous problems into a single coherent pipeline.
"""

import math
import random
from collections import defaultdict
from typing import Optional, Generator


# ===================================================================
# Step 1: Read QC
# ===================================================================

def simulate_fastq_reads(
    gene_expression: dict[str, float],
    gene_lengths: dict[str, int],
    total_reads: int = 10000,
    read_length: int = 100,
    seed: int = 42,
) -> list[dict]:
    """Simulate FASTQ reads based on gene expression levels.

    Higher expression -> more reads from that gene.

    Args:
        gene_expression: Gene -> expression level (arbitrary units).
        gene_lengths: Gene -> length in bp.
        total_reads: Total number of reads to simulate.
        read_length: Length of each read.
        seed: Random seed.

    Returns:
        List of read dicts with gene_origin, sequence, quality.
    """
    random.seed(seed)
    bases = "ACGT"

    # Weight by expression * length (longer genes get more reads)
    weights = {}
    for gene, expr in gene_expression.items():
        length = gene_lengths.get(gene, 1000)
        weights[gene] = expr * length

    total_weight = sum(weights.values())
    if total_weight == 0:
        return []

    reads = []
    for i in range(total_reads):
        # Pick a gene proportional to expression * length
        r = random.uniform(0, total_weight)
        cumulative = 0
        chosen_gene = list(weights.keys())[0]
        for gene, w in weights.items():
            cumulative += w
            if r <= cumulative:
                chosen_gene = gene
                break

        seq = "".join(random.choice(bases) for _ in range(read_length))
        qual = "".join(chr(random.randint(33 + 20, 33 + 40)) for _ in range(read_length))

        reads.append({
            "id": f"read_{i:06d}",
            "sequence": seq,
            "quality": qual,
            "gene_origin": chosen_gene,  # ground truth
        })

    return reads


def quality_control(
    reads: list[dict],
    min_mean_qual: float = 25.0,
) -> dict:
    """Perform quality control on reads.

    Args:
        reads: List of read dicts.
        min_mean_qual: Minimum mean quality to pass.

    Returns:
        QC report dict.
    """
    total = len(reads)
    passed = 0
    qual_scores = []

    for read in reads:
        mean_q = sum(ord(c) - 33 for c in read["quality"]) / len(read["quality"])
        qual_scores.append(mean_q)
        if mean_q >= min_mean_qual:
            passed += 1

    return {
        "total_reads": total,
        "passed_qc": passed,
        "failed_qc": total - passed,
        "pass_rate": passed / total if total > 0 else 0,
        "mean_quality": sum(qual_scores) / len(qual_scores) if qual_scores else 0,
    }


# ===================================================================
# Step 2: Alignment (simulated)
# ===================================================================

def align_reads(
    reads: list[dict],
    alignment_rate: float = 0.95,
    seed: int = 42,
) -> list[dict]:
    """Simulate read alignment (assign reads to genes).

    In reality, BWA/STAR/HISAT2 aligns to a reference genome.
    Here we use the ground truth gene_origin with some noise.

    Args:
        reads: List of read dicts with gene_origin.
        alignment_rate: Fraction of reads that align successfully.
        seed: Random seed.

    Returns:
        List of aligned read dicts.
    """
    random.seed(seed)
    aligned = []
    for read in reads:
        if random.random() < alignment_rate:
            aligned_read = dict(read)
            aligned_read["aligned_gene"] = read["gene_origin"]
            aligned_read["mapping_quality"] = random.randint(20, 60)
            aligned.append(aligned_read)
    return aligned


# ===================================================================
# Step 3: Read Counting
# ===================================================================

def count_reads_per_gene(
    aligned_reads: list[dict],
) -> dict[str, int]:
    """Count the number of aligned reads per gene.

    Args:
        aligned_reads: List of aligned read dicts.

    Returns:
        Gene -> read count.
    """
    counts: dict[str, int] = defaultdict(int)
    for read in aligned_reads:
        gene = read.get("aligned_gene", "unmapped")
        counts[gene] += 1
    return dict(counts)


# ===================================================================
# Step 4: Normalization (TPM)
# ===================================================================

def normalize_to_tpm(
    counts: dict[str, int],
    gene_lengths: dict[str, int],
) -> dict[str, float]:
    """Normalize raw counts to TPM.

    Args:
        counts: Gene -> raw count.
        gene_lengths: Gene -> length in bp.

    Returns:
        Gene -> TPM value.
    """
    # Step 1: RPK
    rpk = {}
    for gene, count in counts.items():
        length_kb = gene_lengths.get(gene, 1000) / 1000.0
        rpk[gene] = count / length_kb if length_kb > 0 else 0

    # Step 2: Scaling factor
    total_rpk = sum(rpk.values())
    if total_rpk == 0:
        return {gene: 0.0 for gene in counts}

    scaling = total_rpk / 1_000_000

    # Step 3: TPM
    return {gene: rpk_val / scaling for gene, rpk_val in rpk.items()}


# ===================================================================
# Step 5: Differential Expression
# ===================================================================

def differential_expression(
    tpm_condition1: dict[str, float],
    tpm_condition2: dict[str, float],
    min_abs_log2fc: float = 1.0,
    pseudocount: float = 1.0,
) -> list[dict]:
    """Simple differential expression analysis.

    Args:
        tpm_condition1: Gene -> TPM in control.
        tpm_condition2: Gene -> TPM in treatment.
        min_abs_log2fc: Minimum |log2FC| to consider significant.
        pseudocount: Added to avoid log(0).

    Returns:
        List of DE gene dicts, sorted by |log2FC|.
    """
    all_genes = set(tpm_condition1.keys()) | set(tpm_condition2.keys())
    results = []

    for gene in all_genes:
        val1 = tpm_condition1.get(gene, 0) + pseudocount
        val2 = tpm_condition2.get(gene, 0) + pseudocount
        log2fc = math.log2(val2 / val1)

        if abs(log2fc) >= min_abs_log2fc:
            results.append({
                "gene": gene,
                "control_tpm": tpm_condition1.get(gene, 0),
                "treatment_tpm": tpm_condition2.get(gene, 0),
                "log2fc": log2fc,
                "direction": "UP" if log2fc > 0 else "DOWN",
            })

    results.sort(key=lambda x: abs(x["log2fc"]), reverse=True)
    return results


# ===================================================================
# Step 6: Report Generation
# ===================================================================

def generate_pipeline_report(
    qc_control: dict,
    qc_treatment: dict,
    counts_control: dict[str, int],
    counts_treatment: dict[str, int],
    tpm_control: dict[str, float],
    tpm_treatment: dict[str, float],
    de_results: list[dict],
) -> str:
    """Generate a comprehensive pipeline report.

    Args:
        qc_control: QC results for control.
        qc_treatment: QC results for treatment.
        counts_control: Raw counts for control.
        counts_treatment: Raw counts for treatment.
        tpm_control: TPM for control.
        tpm_treatment: TPM for treatment.
        de_results: Differential expression results.

    Returns:
        Report string.
    """
    lines = []
    lines.append("=" * 65)
    lines.append("MINI RNA-SEQ ANALYSIS PIPELINE REPORT")
    lines.append("=" * 65)

    # QC Summary
    lines.append("\n1. QUALITY CONTROL")
    lines.append(f"   Control:   {qc_control['total_reads']:,} reads, "
                 f"{qc_control['passed_qc']:,} passed ({qc_control['pass_rate']:.1%}), "
                 f"mean Q={qc_control['mean_quality']:.1f}")
    lines.append(f"   Treatment: {qc_treatment['total_reads']:,} reads, "
                 f"{qc_treatment['passed_qc']:,} passed ({qc_treatment['pass_rate']:.1%}), "
                 f"mean Q={qc_treatment['mean_quality']:.1f}")

    # Alignment summary
    total_control = sum(counts_control.values())
    total_treatment = sum(counts_treatment.values())
    lines.append("\n2. ALIGNMENT")
    lines.append(f"   Control:   {total_control:,} aligned reads across {len(counts_control)} genes")
    lines.append(f"   Treatment: {total_treatment:,} aligned reads across {len(counts_treatment)} genes")

    # Expression summary
    lines.append("\n3. EXPRESSION (TPM)")
    lines.append(f"   {'Gene':>10} {'Control':>12} {'Treatment':>12} {'log2FC':>8}")
    lines.append(f"   {'-'*10} {'-'*12} {'-'*12} {'-'*8}")
    all_genes = sorted(set(tpm_control.keys()) | set(tpm_treatment.keys()))
    for gene in all_genes:
        c = tpm_control.get(gene, 0)
        t = tpm_treatment.get(gene, 0)
        lfc = math.log2((t + 1) / (c + 1))
        lines.append(f"   {gene:>10} {c:>12.1f} {t:>12.1f} {lfc:>+8.2f}")

    # DE summary
    lines.append(f"\n4. DIFFERENTIAL EXPRESSION (|log2FC| >= 1.0)")
    lines.append(f"   Total DE genes: {len(de_results)}")
    up = sum(1 for r in de_results if r["direction"] == "UP")
    down = sum(1 for r in de_results if r["direction"] == "DOWN")
    lines.append(f"   Upregulated:   {up}")
    lines.append(f"   Downregulated: {down}")

    if de_results:
        lines.append(f"\n   Top DE genes:")
        for r in de_results[:5]:
            lines.append(f"     {r['gene']:>10}: log2FC={r['log2fc']:+.2f} ({r['direction']})")

    lines.append("\n" + "=" * 65)
    return "\n".join(lines)


# ===================================================================
# Main Pipeline
# ===================================================================

def run_rnaseq_pipeline(
    control_expression: dict[str, float],
    treatment_expression: dict[str, float],
    gene_lengths: dict[str, int],
    n_reads: int = 10000,
) -> str:
    """Run the complete mini RNA-seq pipeline.

    Args:
        control_expression: True expression levels for control.
        treatment_expression: True expression levels for treatment.
        gene_lengths: Gene -> length in bp.
        n_reads: Number of reads per sample.

    Returns:
        Pipeline report.
    """
    print("Step 1: Simulating and QC'ing reads...")
    reads_control = simulate_fastq_reads(control_expression, gene_lengths, n_reads, seed=42)
    reads_treatment = simulate_fastq_reads(treatment_expression, gene_lengths, n_reads, seed=99)
    qc_control = quality_control(reads_control)
    qc_treatment = quality_control(reads_treatment)

    print("Step 2: Aligning reads...")
    aligned_control = align_reads(reads_control, seed=42)
    aligned_treatment = align_reads(reads_treatment, seed=99)

    print("Step 3: Counting reads per gene...")
    counts_control = count_reads_per_gene(aligned_control)
    counts_treatment = count_reads_per_gene(aligned_treatment)

    print("Step 4: Normalizing to TPM...")
    tpm_control = normalize_to_tpm(counts_control, gene_lengths)
    tpm_treatment = normalize_to_tpm(counts_treatment, gene_lengths)

    print("Step 5: Differential expression analysis...")
    de_results = differential_expression(tpm_control, tpm_treatment)

    print("Step 6: Generating report...")
    report = generate_pipeline_report(
        qc_control, qc_treatment,
        counts_control, counts_treatment,
        tpm_control, tpm_treatment,
        de_results,
    )

    return report


if __name__ == "__main__":
    # Gene lengths
    gene_lengths = {
        "TP53": 2629, "BRCA1": 7088, "EGFR": 6068, "MYC": 5192,
        "GAPDH": 1310, "ACTB": 1852, "KRAS": 4500, "PTEN": 9027,
        "VEGF": 3600, "BCL2": 5200,
    }

    # Simulated true expression levels
    control_expression = {
        "TP53": 50, "BRCA1": 30, "EGFR": 20, "MYC": 40,
        "GAPDH": 200, "ACTB": 180, "KRAS": 15, "PTEN": 45,
        "VEGF": 25, "BCL2": 35,
    }

    # Treatment: some genes up, some down, housekeepers stable
    treatment_expression = {
        "TP53": 150,   # UP (DNA damage response)
        "BRCA1": 80,   # UP (repair)
        "EGFR": 5,     # DOWN (targeted therapy)
        "MYC": 10,     # DOWN (anti-proliferative)
        "GAPDH": 195,  # Stable (housekeeping)
        "ACTB": 185,   # Stable (housekeeping)
        "KRAS": 12,    # Slight down
        "PTEN": 100,   # UP (tumor suppressor)
        "VEGF": 8,     # DOWN (anti-angiogenic)
        "BCL2": 10,    # DOWN (pro-apoptotic shift)
    }

    print("=== Mini RNA-seq Analysis Pipeline ===\n")
    report = run_rnaseq_pipeline(
        control_expression,
        treatment_expression,
        gene_lengths,
        n_reads=10000,
    )
    print(f"\n{report}")
