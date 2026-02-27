"""
83. Merge Metadata with Expression Data

Problem:
    Expression data alone is not enough for analysis -- you also need sample
    metadata (patient age, sex, tissue type, treatment group, batch, etc.).
    This script demonstrates how to merge metadata with expression data
    and use metadata for grouping and filtering.

Biological Context:
    Clinical metadata drives the biological questions:
    - "Which genes differ between male and female patients?"
    - "Does treatment response correlate with gene expression?"
    - "Are batch effects confounding our results?"
    Properly linking metadata to expression data is critical for any
    meaningful analysis.
"""

import csv
import os
from typing import Dict, List, Any, Optional, Tuple


def create_sample_metadata() -> List[Dict[str, str]]:
    """Create sample metadata for demonstration."""
    return [
        {"sample_id": "S001", "patient_id": "P01", "condition": "Tumor",
         "tissue": "Lung",   "stage": "III", "age": "62", "sex": "M", "batch": "B1"},
        {"sample_id": "S002", "patient_id": "P02", "condition": "Tumor",
         "tissue": "Lung",   "stage": "II",  "age": "55", "sex": "F", "batch": "B1"},
        {"sample_id": "S003", "patient_id": "P03", "condition": "Tumor",
         "tissue": "Lung",   "stage": "IV",  "age": "70", "sex": "M", "batch": "B2"},
        {"sample_id": "S004", "patient_id": "P04", "condition": "Normal",
         "tissue": "Lung",   "stage": "NA",  "age": "58", "sex": "F", "batch": "B1"},
        {"sample_id": "S005", "patient_id": "P05", "condition": "Normal",
         "tissue": "Lung",   "stage": "NA",  "age": "65", "sex": "M", "batch": "B2"},
        {"sample_id": "S006", "patient_id": "P06", "condition": "Normal",
         "tissue": "Lung",   "stage": "NA",  "age": "48", "sex": "F", "batch": "B2"},
    ]


def create_sample_expression() -> Dict[str, Dict[str, float]]:
    """Create sample expression data for demonstration."""
    return {
        "EGFR":   {"S001": 88, "S002": 72, "S003": 95, "S004": 20, "S005": 22, "S006": 18},
        "TP53":   {"S001": 45, "S002": 50, "S003": 42, "S004": 40, "S005": 38, "S006": 42},
        "MYC":    {"S001": 65, "S002": 58, "S003": 70, "S004": 28, "S005": 25, "S006": 30},
        "PTEN":   {"S001": 8,  "S002": 12, "S003": 6,  "S004": 35, "S005": 38, "S006": 32},
        "CDH1":   {"S001": 5,  "S002": 8,  "S003": 4,  "S004": 30, "S005": 28, "S006": 32},
        "VEGFA":  {"S001": 70, "S002": 55, "S003": 80, "S004": 15, "S005": 12, "S006": 18},
        "GAPDH":  {"S001": 100,"S002": 98, "S003": 102,"S004": 99, "S005": 101,"S006": 100},
    }


def merge_metadata_expression(
    expression: Dict[str, Dict[str, float]],
    metadata: List[Dict[str, str]],
    sample_id_field: str = "sample_id"
) -> List[Dict[str, Any]]:
    """
    Merge expression data with metadata into a list of combined records.

    Each record contains all metadata fields plus expression values for
    each gene.

    Args:
        expression: Gene -> {sample: value} dict.
        metadata: List of metadata dicts, each with a sample ID field.
        sample_id_field: Key in metadata dicts that matches expression keys.

    Returns:
        List of merged dicts (one per sample).
    """
    genes = list(expression.keys())
    merged = []

    for meta in metadata:
        sample_id = meta[sample_id_field]
        record = dict(meta)  # Copy metadata

        # Add expression values
        for gene in genes:
            if sample_id in expression[gene]:
                record[f"expr_{gene}"] = expression[gene][sample_id]
            else:
                record[f"expr_{gene}"] = None

        merged.append(record)

    return merged


def group_by_metadata(merged: List[Dict[str, Any]],
                      group_field: str) -> Dict[str, List[Dict[str, Any]]]:
    """
    Group merged records by a metadata field.

    Args:
        merged: List of merged records.
        group_field: Metadata field to group by (e.g., "condition", "sex").

    Returns:
        Dict mapping group value -> list of records.
    """
    groups: Dict[str, List[Dict[str, Any]]] = {}
    for record in merged:
        key = record.get(group_field, "Unknown")
        groups.setdefault(key, []).append(record)
    return groups


def filter_by_metadata(merged: List[Dict[str, Any]],
                       field: str,
                       value: str) -> List[Dict[str, Any]]:
    """Filter merged records where field == value."""
    return [r for r in merged if r.get(field) == value]


def save_merged_csv(merged: List[Dict[str, Any]], filepath: str) -> None:
    """Save merged data to CSV."""
    if not merged:
        return
    fieldnames = list(merged[0].keys())
    with open(filepath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(merged)


if __name__ == "__main__":
    print("=== Merge Metadata with Expression Data ===\n")

    metadata = create_sample_metadata()
    expression = create_sample_expression()
    genes = list(expression.keys())

    # Show metadata
    print("--- Sample Metadata ---")
    fields = ["sample_id", "condition", "tissue", "stage", "age", "sex", "batch"]
    print("  " + "  ".join(f"{f:<12}" for f in fields))
    print("  " + "-" * (13 * len(fields)))
    for m in metadata:
        print("  " + "  ".join(f"{m[f]:<12}" for f in fields))

    # Merge
    merged = merge_metadata_expression(expression, metadata)

    print(f"\n--- Merged Data ({len(merged)} records x {len(merged[0])} fields) ---")
    # Show a few columns
    show_genes = ["EGFR", "PTEN", "GAPDH"]
    print(f"  {'Sample':<8} {'Cond':<8} {'Sex':<5} {'Age':<5} {'Batch':<6}",
          end="")
    for g in show_genes:
        print(f" {g:>8}", end="")
    print()
    for r in merged:
        print(f"  {r['sample_id']:<8} {r['condition']:<8} {r['sex']:<5} "
              f"{r['age']:<5} {r['batch']:<6}", end="")
        for g in show_genes:
            print(f" {r[f'expr_{g}']:>8.0f}", end="")
        print()

    # Group by condition
    print("\n--- Group by Condition ---")
    groups = group_by_metadata(merged, "condition")
    for condition, records in groups.items():
        sample_ids = [r["sample_id"] for r in records]
        print(f"  {condition}: {', '.join(sample_ids)}")

        # Mean expression per gene
        print(f"    Mean expression: ", end="")
        for gene in ["EGFR", "MYC", "PTEN"]:
            values = [r[f"expr_{gene}"] for r in records if r[f"expr_{gene}"] is not None]
            mean_val = sum(values) / len(values) if values else 0
            print(f"{gene}={mean_val:.1f}  ", end="")
        print()

    # Group by sex
    print("\n--- Group by Sex ---")
    sex_groups = group_by_metadata(merged, "sex")
    for sex, records in sex_groups.items():
        sample_ids = [r["sample_id"] for r in records]
        print(f"  {sex}: {', '.join(sample_ids)} (n={len(records)})")

    # Filter by batch
    print("\n--- Filter: Batch B1 Only ---")
    batch1 = filter_by_metadata(merged, "batch", "B1")
    for r in batch1:
        print(f"  {r['sample_id']} ({r['condition']}, {r['sex']})")

    # Save merged data
    outfile = os.path.join(os.path.dirname(__file__), "merged_output.csv")
    save_merged_csv(merged, outfile)
    print(f"\nSaved merged data to: {outfile}")

    # Verify and clean up
    with open(outfile, "r") as f:
        lines = f.readlines()
    print(f"  ({len(lines) - 1} data rows, {len(lines[0].split(','))} columns)")
    os.remove(outfile)
    print("  Cleaned up temporary file.")
