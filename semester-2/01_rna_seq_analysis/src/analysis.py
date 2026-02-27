#!/usr/bin/env python3
"""
RNA-Seq Differential Expression Analysis

This script performs a simplified differential expression analysis on a gene
expression count matrix. It compares two groups (Treatment vs Control) to
identify genes that are significantly up-regulated or down-regulated.

Pipeline:
    1. Read expression matrix and sample metadata
    2. Separate samples by condition (Treatment / Control)
    3. For each gene, compute fold change, log2 fold change, and t-test p-value
    4. Apply Benjamini-Hochberg FDR correction
    5. Classify genes as up-regulated, down-regulated, or not significant
    6. Write results, volcano plot data, and a summary report

Usage:
    python src/analysis.py

Author: Sabiha | Semester 2 Bioinformatics Portfolio
"""

import csv
import math
import os
import sys
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Data I/O
# ---------------------------------------------------------------------------

def read_expression_matrix(filepath: str) -> Tuple[List[str], List[str], Dict[str, List[float]]]:
    """Read a CSV expression matrix and return gene names, sample names, and data.

    Returns:
        genes: List of gene identifiers.
        samples: List of sample identifiers (column headers).
        data: Dict mapping gene -> list of expression values (same order as samples).
    """
    genes: List[str] = []
    samples: List[str] = []
    data: Dict[str, List[float]] = {}

    with open(filepath, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        samples = header[1:]  # first column is gene name

        for row in reader:
            gene = row[0].strip()
            values = [float(v) for v in row[1:]]
            genes.append(gene)
            data[gene] = values

    return genes, samples, data


def read_sample_info(filepath: str) -> Dict[str, str]:
    """Read sample metadata CSV and return {sample_id: condition}."""
    info: Dict[str, str] = {}
    with open(filepath, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            info[row["sample_id"].strip()] = row["condition"].strip()
    return info


# ---------------------------------------------------------------------------
# Statistics helpers (implemented from scratch)
# ---------------------------------------------------------------------------

def mean(values: List[float]) -> float:
    """Arithmetic mean."""
    return sum(values) / len(values)


def variance(values: List[float], ddof: int = 1) -> float:
    """Sample variance with given degrees-of-freedom correction.

    Args:
        values: Numeric list.
        ddof: Delta degrees of freedom (1 for sample variance).
    """
    m = mean(values)
    return sum((x - m) ** 2 for x in values) / (len(values) - ddof)


def std_dev(values: List[float], ddof: int = 1) -> float:
    """Sample standard deviation."""
    return math.sqrt(variance(values, ddof))


def welch_t_test(group_a: List[float], group_b: List[float]) -> Tuple[float, float]:
    """Perform Welch's two-sample t-test (unequal variances).

    Returns:
        t_stat: The t-statistic.
        p_value: Two-tailed p-value (approximated via t-distribution).
    """
    n_a, n_b = len(group_a), len(group_b)
    mean_a, mean_b = mean(group_a), mean(group_b)
    var_a, var_b = variance(group_a), variance(group_b)

    # Avoid division by zero when variance is essentially zero
    se = math.sqrt(var_a / n_a + var_b / n_b) if (var_a + var_b) > 0 else 1e-10

    t_stat = (mean_a - mean_b) / se if se > 0 else 0.0

    # Welch-Satterthwaite degrees of freedom
    numerator = (var_a / n_a + var_b / n_b) ** 2
    denom = ((var_a / n_a) ** 2 / (n_a - 1) + (var_b / n_b) ** 2 / (n_b - 1))
    df = numerator / denom if denom > 0 else 1.0

    p_value = two_tailed_p_from_t(t_stat, df)
    return t_stat, p_value


def two_tailed_p_from_t(t: float, df: float) -> float:
    """Approximate two-tailed p-value from t-distribution.

    Uses the regularised incomplete beta function relationship:
        p = I_{df/(df+t^2)}(df/2, 1/2)

    This is a numerical approximation suitable for educational purposes.
    """
    t = abs(t)
    x = df / (df + t * t)
    p = regularized_incomplete_beta(df / 2.0, 0.5, x)
    return p


def regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function I_x(a, b) via continued fraction.

    Uses the Lentz algorithm for the continued-fraction expansion.
    Accurate to ~1e-10 for typical gene expression t-test parameters.
    """
    if x < 0.0 or x > 1.0:
        return 0.0
    if x == 0.0 or x == 1.0:
        return x

    # Use symmetry relation when x > (a+1)/(a+b+2)
    if x > (a + 1.0) / (a + b + 2.0):
        return 1.0 - regularized_incomplete_beta(b, a, 1.0 - x)

    ln_prefix = (
        log_gamma(a + b) - log_gamma(a) - log_gamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    prefix = math.exp(ln_prefix)

    # Continued fraction (Lentz's method)
    TINY = 1e-30
    MAX_ITER = 200
    EPS = 1e-10

    f = TINY
    c = TINY
    d = 0.0

    for m in range(MAX_ITER):
        if m == 0:
            numerator = 1.0
        else:
            k = m
            if k % 2 == 0:
                j = k // 2
                numerator = (j * (b - j) * x) / ((a + 2 * j - 1) * (a + 2 * j))
            else:
                j = (k + 1) // 2
                numerator = -((a + j) * (a + b + j) * x) / ((a + 2 * j) * (a + 2 * j + 1))

        d = 1.0 + numerator * d
        if abs(d) < TINY:
            d = TINY
        d = 1.0 / d

        c = 1.0 + numerator / c
        if abs(c) < TINY:
            c = TINY

        delta = c * d
        f *= delta
        if abs(delta - 1.0) < EPS:
            break

    return prefix * (f - 1.0) / a  # subtract 1 because first term was 1


def log_gamma(x: float) -> float:
    """Lanczos approximation of log(Gamma(x))."""
    if x <= 0:
        return 0.0
    coeff = [
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.001208650973866179,
        -0.000005395239384953,
    ]
    y = x
    tmp = x + 5.5
    tmp -= (x - 0.5) * math.log(tmp)
    ser = 1.000000000190015
    for c in coeff:
        y += 1.0
        ser += c / y
    return -tmp + math.log(2.5066282746310005 * ser / x)


# ---------------------------------------------------------------------------
# Multiple testing correction
# ---------------------------------------------------------------------------

def benjamini_hochberg(p_values: List[float]) -> List[float]:
    """Apply Benjamini-Hochberg FDR correction to a list of p-values.

    Returns:
        List of adjusted p-values in the original order.
    """
    n = len(p_values)
    indexed = sorted(enumerate(p_values), key=lambda t: t[1])
    adjusted = [0.0] * n

    cumulative_min = 1.0
    for rank_idx in range(n - 1, -1, -1):
        original_idx, p = indexed[rank_idx]
        rank = rank_idx + 1  # 1-based rank
        adj_p = p * n / rank
        cumulative_min = min(cumulative_min, adj_p)
        adjusted[original_idx] = min(cumulative_min, 1.0)

    return adjusted


# ---------------------------------------------------------------------------
# Core analysis
# ---------------------------------------------------------------------------

def compute_differential_expression(
    genes: List[str],
    samples: List[str],
    data: Dict[str, List[float]],
    sample_info: Dict[str, str],
    fc_threshold: float = 1.0,
    pvalue_threshold: float = 0.05,
) -> List[Dict]:
    """Run differential expression analysis for all genes.

    Args:
        genes: Gene identifiers.
        samples: Sample identifiers (matching column order in data).
        data: Gene -> expression values.
        sample_info: sample_id -> condition.
        fc_threshold: Absolute log2FC cutoff for significance.
        pvalue_threshold: Adjusted p-value cutoff for significance.

    Returns:
        List of result dicts, one per gene.
    """
    # Partition sample indices by condition
    control_idx = [i for i, s in enumerate(samples) if sample_info.get(s) == "Control"]
    treatment_idx = [i for i, s in enumerate(samples) if sample_info.get(s) == "Treatment"]

    if not control_idx or not treatment_idx:
        print("ERROR: Could not find both Control and Treatment samples.")
        sys.exit(1)

    print(f"  Control samples  ({len(control_idx)}): {[samples[i] for i in control_idx]}")
    print(f"  Treatment samples ({len(treatment_idx)}): {[samples[i] for i in treatment_idx]}")

    raw_results: List[Dict] = []
    p_values: List[float] = []

    for gene in genes:
        expr = data[gene]
        ctrl_vals = [expr[i] for i in control_idx]
        treat_vals = [expr[i] for i in treatment_idx]

        mean_ctrl = mean(ctrl_vals)
        mean_treat = mean(treat_vals)

        # Fold change (Treatment / Control); avoid division by zero
        fc = mean_treat / mean_ctrl if mean_ctrl > 0 else float("inf")
        log2fc = math.log2(fc) if fc > 0 else 0.0

        _, p_val = welch_t_test(treat_vals, ctrl_vals)
        p_values.append(p_val)

        raw_results.append({
            "gene": gene,
            "mean_control": round(mean_ctrl, 2),
            "mean_treatment": round(mean_treat, 2),
            "fold_change": round(fc, 4),
            "log2_fold_change": round(log2fc, 4),
            "p_value": p_val,
        })

    # Multiple testing correction
    adj_p = benjamini_hochberg(p_values)

    for i, res in enumerate(raw_results):
        res["adjusted_p_value"] = adj_p[i]

        if adj_p[i] < pvalue_threshold and res["log2_fold_change"] > fc_threshold:
            res["regulation"] = "Up"
        elif adj_p[i] < pvalue_threshold and res["log2_fold_change"] < -fc_threshold:
            res["regulation"] = "Down"
        else:
            res["regulation"] = "Not significant"

    return raw_results


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_de_results(results: List[Dict], filepath: str) -> None:
    """Write full differential expression results table to CSV."""
    fieldnames = [
        "gene", "mean_control", "mean_treatment", "fold_change",
        "log2_fold_change", "p_value", "adjusted_p_value", "regulation",
    ]
    with open(filepath, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in sorted(results, key=lambda r: r["adjusted_p_value"]):
            formatted = dict(row)
            formatted["p_value"] = f"{row['p_value']:.6e}"
            formatted["adjusted_p_value"] = f"{row['adjusted_p_value']:.6e}"
            writer.writerow(formatted)
    print(f"  -> {filepath}")


def write_volcano_data(results: List[Dict], filepath: str) -> None:
    """Write volcano plot data: log2FC vs -log10(adjusted p-value)."""
    with open(filepath, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["gene", "log2_fold_change", "neg_log10_pvalue", "significant"])
        for r in results:
            adj_p = r["adjusted_p_value"]
            neg_log10 = -math.log10(adj_p) if adj_p > 0 else 300.0
            sig = "Yes" if r["regulation"] != "Not significant" else "No"
            writer.writerow([r["gene"], r["log2_fold_change"], round(neg_log10, 4), sig])
    print(f"  -> {filepath}")


def write_summary_report(results: List[Dict], filepath: str) -> None:
    """Write a human-readable text summary report."""
    total = len(results)
    up = [r for r in results if r["regulation"] == "Up"]
    down = [r for r in results if r["regulation"] == "Down"]
    not_sig = [r for r in results if r["regulation"] == "Not significant"]

    # Sort by absolute log2FC for top genes
    up_sorted = sorted(up, key=lambda r: r["log2_fold_change"], reverse=True)
    down_sorted = sorted(down, key=lambda r: r["log2_fold_change"])

    lines: List[str] = []
    lines.append("=" * 60)
    lines.append("  RNA-Seq Differential Expression Analysis Report")
    lines.append("=" * 60)
    lines.append("")
    lines.append("ANALYSIS PARAMETERS")
    lines.append(f"  Fold-change threshold : |log2FC| > 1.0")
    lines.append(f"  P-value threshold     : adjusted p < 0.05")
    lines.append(f"  Correction method     : Benjamini-Hochberg FDR")
    lines.append("")
    lines.append("-" * 60)
    lines.append("SUMMARY")
    lines.append("-" * 60)
    lines.append(f"  Total genes analyzed            : {total}")
    lines.append(f"  Significantly differentially expressed : {len(up) + len(down)}")
    lines.append(f"    Up-regulated   (Treatment > Control) : {len(up)}")
    lines.append(f"    Down-regulated (Treatment < Control) : {len(down)}")
    lines.append(f"  Not significant                        : {len(not_sig)}")
    lines.append("")

    if up_sorted:
        lines.append("-" * 60)
        lines.append("TOP UP-REGULATED GENES")
        lines.append("-" * 60)
        lines.append(f"  {'Gene':<12} {'log2FC':>10} {'Adj. p-value':>15} {'Mean Ctrl':>12} {'Mean Treat':>12}")
        for r in up_sorted[:10]:
            lines.append(
                f"  {r['gene']:<12} {r['log2_fold_change']:>10.3f} "
                f"{r['adjusted_p_value']:>15.4e} "
                f"{r['mean_control']:>12.1f} {r['mean_treatment']:>12.1f}"
            )
        lines.append("")

    if down_sorted:
        lines.append("-" * 60)
        lines.append("TOP DOWN-REGULATED GENES")
        lines.append("-" * 60)
        lines.append(f"  {'Gene':<12} {'log2FC':>10} {'Adj. p-value':>15} {'Mean Ctrl':>12} {'Mean Treat':>12}")
        for r in down_sorted[:10]:
            lines.append(
                f"  {r['gene']:<12} {r['log2_fold_change']:>10.3f} "
                f"{r['adjusted_p_value']:>15.4e} "
                f"{r['mean_control']:>12.1f} {r['mean_treatment']:>12.1f}"
            )
        lines.append("")

    # Volcano plot ASCII sketch
    lines.append("-" * 60)
    lines.append("VOLCANO PLOT GUIDE")
    lines.append("-" * 60)
    lines.append("  The volcano_data.csv can be plotted with any tool.")
    lines.append("  X-axis: log2 Fold Change  |  Y-axis: -log10(adj. p-value)")
    lines.append("  Points in upper-left  = significantly down-regulated")
    lines.append("  Points in upper-right = significantly up-regulated")
    lines.append("  Points near center    = not significant")
    lines.append("")
    lines.append("=" * 60)
    lines.append("  End of Report")
    lines.append("=" * 60)

    report = "\n".join(lines) + "\n"
    with open(filepath, "w") as fh:
        fh.write(report)
    print(f"  -> {filepath}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Entry point for the RNA-Seq differential expression pipeline."""
    # Resolve paths relative to the project root (one level up from src/)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)

    expression_file = os.path.join(project_dir, "data", "expression_data.csv")
    sample_file = os.path.join(project_dir, "data", "sample_info.csv")
    output_dir = os.path.join(project_dir, "output")

    os.makedirs(output_dir, exist_ok=True)

    print("=" * 60)
    print("  RNA-Seq Differential Expression Analysis")
    print("=" * 60)

    # Step 1 — Read data
    print("\n[1/4] Reading expression data ...")
    genes, samples, data = read_expression_matrix(expression_file)
    print(f"  Loaded {len(genes)} genes across {len(samples)} samples.")

    print("\n[2/4] Reading sample metadata ...")
    sample_info = read_sample_info(sample_file)

    # Step 2 — Differential expression
    print("\n[3/4] Computing differential expression ...")
    results = compute_differential_expression(genes, samples, data, sample_info)

    up_count = sum(1 for r in results if r["regulation"] == "Up")
    down_count = sum(1 for r in results if r["regulation"] == "Down")
    print(f"  Found {up_count} up-regulated and {down_count} down-regulated genes.")

    # Step 3 — Write outputs
    print("\n[4/4] Writing output files ...")
    write_de_results(results, os.path.join(output_dir, "de_results.csv"))
    write_volcano_data(results, os.path.join(output_dir, "volcano_data.csv"))
    write_summary_report(results, os.path.join(output_dir, "summary_report.txt"))

    print("\nDone. Check the output/ directory for results.\n")


if __name__ == "__main__":
    main()
