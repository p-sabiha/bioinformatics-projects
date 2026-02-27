"""
76. Compare Tumor vs Normal Samples

Problem:
    A common bioinformatics task is comparing gene expression between tumor
    and matched normal tissue samples from the same patients. This script
    performs a paired comparison, computing fold changes and identifying
    genes with the largest tumor-normal differences.

Biological Context:
    In cancer genomics, matched tumor-normal comparisons are the gold standard.
    By comparing a patient's tumor tissue to their own normal tissue, patient-
    specific variation is controlled for. Genes consistently up-regulated in
    tumors across multiple patients are candidate oncogenes; those consistently
    down-regulated are candidate tumor suppressors.
"""

import math
import statistics
from typing import Dict, List, Tuple


def paired_tumor_normal_analysis(
    expression: Dict[str, Dict[str, float]],
    patient_ids: List[str],
    tumor_suffix: str = "_Tumor",
    normal_suffix: str = "_Normal",
    pseudocount: float = 0.1
) -> List[Dict]:
    """
    Perform paired tumor vs normal comparison for each gene.

    For each patient, computes the tumor/normal ratio, then summarizes
    across patients.

    Args:
        expression: Gene -> {sample: value} dict.
        patient_ids: List of patient identifiers.
        tumor_suffix: Suffix added to patient ID for tumor sample names.
        normal_suffix: Suffix added to patient ID for normal sample names.
        pseudocount: Added to avoid division by zero.

    Returns:
        List of result dicts sorted by consistency of change.
    """
    results = []

    for gene, values in expression.items():
        log2_ratios = []
        tumor_vals = []
        normal_vals = []

        for patient in patient_ids:
            t_sample = patient + tumor_suffix
            n_sample = patient + normal_suffix
            t_val = values.get(t_sample, 0.0)
            n_val = values.get(n_sample, 0.0)

            tumor_vals.append(t_val)
            normal_vals.append(n_val)

            ratio = (t_val + pseudocount) / (n_val + pseudocount)
            log2_ratios.append(math.log2(ratio))

        mean_log2fc = statistics.mean(log2_ratios)
        std_log2fc = statistics.stdev(log2_ratios) if len(log2_ratios) > 1 else 0.0

        # Consistency: how many patients show the same direction of change
        n_up = sum(1 for r in log2_ratios if r > 0)
        n_down = sum(1 for r in log2_ratios if r < 0)
        consistency = max(n_up, n_down) / len(log2_ratios)

        # Simple paired t-test (one-sample t-test on log2 ratios vs 0)
        if std_log2fc > 0 and len(log2_ratios) > 1:
            t_stat = mean_log2fc / (std_log2fc / math.sqrt(len(log2_ratios)))
        else:
            t_stat = float('inf') if mean_log2fc != 0 else 0.0

        results.append({
            "gene": gene,
            "mean_tumor": statistics.mean(tumor_vals),
            "mean_normal": statistics.mean(normal_vals),
            "mean_log2fc": mean_log2fc,
            "std_log2fc": std_log2fc,
            "consistency": consistency,
            "n_up": n_up,
            "n_down": n_down,
            "t_statistic": t_stat,
            "per_patient_log2fc": log2_ratios,
        })

    # Sort by |mean_log2fc| descending
    results.sort(key=lambda r: abs(r["mean_log2fc"]), reverse=True)
    return results


if __name__ == "__main__":
    # 5 patients with matched tumor and normal samples
    patients = ["P001", "P002", "P003", "P004", "P005"]
    tumor_samples = [p + "_Tumor" for p in patients]
    normal_samples = [p + "_Normal" for p in patients]

    expression = {
        # Oncogenes - consistently up in tumors
        "EGFR":  {"P001_Tumor": 88, "P002_Tumor": 95, "P003_Tumor": 82, "P004_Tumor": 90, "P005_Tumor": 85,
                  "P001_Normal": 20, "P002_Normal": 22, "P003_Normal": 18, "P004_Normal": 25, "P005_Normal": 21},
        "MYC":   {"P001_Tumor": 65, "P002_Tumor": 70, "P003_Tumor": 62, "P004_Tumor": 68, "P005_Tumor": 72,
                  "P001_Normal": 28, "P002_Normal": 30, "P003_Normal": 25, "P004_Normal": 32, "P005_Normal": 27},
        "KRAS":  {"P001_Tumor": 50, "P002_Tumor": 55, "P003_Tumor": 48, "P004_Tumor": 52, "P005_Tumor": 58,
                  "P001_Normal": 22, "P002_Normal": 20, "P003_Normal": 24, "P004_Normal": 21, "P005_Normal": 23},

        # Tumor suppressors - consistently down in tumors
        "PTEN":  {"P001_Tumor": 8,  "P002_Tumor": 10, "P003_Tumor": 7,  "P004_Tumor": 9,  "P005_Tumor": 6,
                  "P001_Normal": 35, "P002_Normal": 38, "P003_Normal": 32, "P004_Normal": 40, "P005_Normal": 36},
        "CDH1":  {"P001_Tumor": 5,  "P002_Tumor": 7,  "P003_Tumor": 4,  "P004_Tumor": 6,  "P005_Tumor": 8,
                  "P001_Normal": 28, "P002_Normal": 32, "P003_Normal": 26, "P004_Normal": 30, "P005_Normal": 29},
        "RB1":   {"P001_Tumor": 12, "P002_Tumor": 14, "P003_Tumor": 10, "P004_Tumor": 15, "P005_Tumor": 11,
                  "P001_Normal": 40, "P002_Normal": 42, "P003_Normal": 38, "P004_Normal": 44, "P005_Normal": 41},

        # Housekeeping - stable across conditions
        "GAPDH": {"P001_Tumor": 100,"P002_Tumor": 102,"P003_Tumor": 98, "P004_Tumor": 101,"P005_Tumor": 99,
                  "P001_Normal": 99, "P002_Normal": 101,"P003_Normal": 100,"P004_Normal": 98, "P005_Normal": 102},
        "ACTB":  {"P001_Tumor": 115,"P002_Tumor": 112,"P003_Tumor": 118,"P004_Tumor": 110,"P005_Tumor": 114,
                  "P001_Normal": 112,"P002_Normal": 115,"P003_Normal": 110,"P004_Normal": 116,"P005_Normal": 113},

        # Mixed / inconsistent
        "TP53":  {"P001_Tumor": 50, "P002_Tumor": 30, "P003_Tumor": 55, "P004_Tumor": 25, "P005_Tumor": 45,
                  "P001_Normal": 40, "P002_Normal": 42, "P003_Normal": 38, "P004_Normal": 44, "P005_Normal": 41},
    }

    print("=== Tumor vs Normal Paired Analysis (5 Patients) ===\n")

    results = paired_tumor_normal_analysis(expression, patients)

    # Full results table
    print(f"{'Gene':<8} {'T_Mean':>8} {'N_Mean':>8} {'log2FC':>8} {'SD':>6} {'Consist':>8} {'Direction':>10}")
    print("-" * 68)

    for r in results:
        if r["mean_log2fc"] > 0.5:
            direction = f"UP ({r['n_up']}/{len(patients)})"
        elif r["mean_log2fc"] < -0.5:
            direction = f"DOWN ({r['n_down']}/{len(patients)})"
        else:
            direction = "stable"

        print(f"{r['gene']:<8} {r['mean_tumor']:>8.1f} {r['mean_normal']:>8.1f} "
              f"{r['mean_log2fc']:>+8.2f} {r['std_log2fc']:>6.2f} "
              f"{r['consistency']:>7.0%} {direction:>10}")

    # Per-patient detail for top gene
    print(f"\n--- Per-Patient Detail for Top Gene: {results[0]['gene']} ---")
    top = results[0]
    print(f"{'Patient':<10} {'Tumor':>8} {'Normal':>8} {'log2FC':>8}")
    for i, patient in enumerate(patients):
        t_val = expression[top['gene']][patient + "_Tumor"]
        n_val = expression[top['gene']][patient + "_Normal"]
        print(f"{patient:<10} {t_val:>8.1f} {n_val:>8.1f} {top['per_patient_log2fc'][i]:>+8.2f}")

    # Classify genes
    print("\n--- Gene Classification ---")
    oncogenes = [r['gene'] for r in results if r['mean_log2fc'] > 1.0 and r['consistency'] >= 0.8]
    suppressors = [r['gene'] for r in results if r['mean_log2fc'] < -1.0 and r['consistency'] >= 0.8]
    housekeeping = [r['gene'] for r in results if abs(r['mean_log2fc']) < 0.3]

    print(f"  Candidate oncogenes (up in tumor):       {', '.join(oncogenes) or 'none'}")
    print(f"  Candidate tumor suppressors (down):      {', '.join(suppressors) or 'none'}")
    print(f"  Housekeeping (stable):                   {', '.join(housekeeping) or 'none'}")
