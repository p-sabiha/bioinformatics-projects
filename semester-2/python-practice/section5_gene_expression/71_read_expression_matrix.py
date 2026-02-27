"""
71. Read Expression Matrix from CSV/TSV

Problem:
    Gene expression data is typically stored as a matrix where rows represent
    genes and columns represent samples (e.g., patients, cell lines, time points).
    This script reads such a matrix from a CSV or TSV file and stores it as a
    structured Python dictionary for downstream analysis.

Biological Context:
    RNA-seq or microarray experiments produce expression matrices. Each cell
    contains a numeric value representing how actively a gene is being
    transcribed in a given sample. Being able to parse this data is the
    first step in any expression analysis pipeline.
"""

import csv
import os
from typing import Dict, List, Tuple


def read_expression_matrix(filepath: str, delimiter: str = ",") -> Tuple[List[str], List[str], Dict[str, Dict[str, float]]]:
    """
    Read a gene expression matrix from a CSV or TSV file.

    Args:
        filepath: Path to the expression matrix file.
        delimiter: Column delimiter (',' for CSV, '\\t' for TSV).

    Returns:
        A tuple of (gene_names, sample_names, expression_dict) where
        expression_dict maps gene -> {sample: value}.
    """
    gene_names: List[str] = []
    sample_names: List[str] = []
    expression: Dict[str, Dict[str, float]] = {}

    with open(filepath, "r", newline="") as f:
        reader = csv.reader(f, delimiter=delimiter)
        header = next(reader)
        # First column is usually "Gene" or similar label; rest are sample names
        sample_names = header[1:]

        for row in reader:
            gene = row[0]
            gene_names.append(gene)
            values = {}
            for i, sample in enumerate(sample_names):
                try:
                    values[sample] = float(row[i + 1])
                except (ValueError, IndexError):
                    values[sample] = 0.0
            expression[gene] = values

    return gene_names, sample_names, expression


def create_sample_file(filepath: str, delimiter: str = ",") -> None:
    """Create a sample expression matrix file for demonstration."""
    header = ["Gene", "Sample_A", "Sample_B", "Sample_C", "Sample_D"]
    data = [
        ["BRCA1",  "12.5", "15.3", "9.8",  "14.1"],
        ["TP53",   "45.2", "38.7", "50.1", "42.3"],
        ["EGFR",   "8.1",  "7.9",  "22.4", "6.5"],
        ["MYC",    "30.0", "28.5", "35.2", "31.8"],
        ["KRAS",   "5.6",  "6.1",  "18.9", "5.3"],
        ["PTEN",   "20.3", "22.1", "10.5", "19.8"],
        ["RB1",    "15.7", "14.9", "8.2",  "16.0"],
        ["APC",    "10.2", "11.0", "4.5",  "9.8"],
        ["VEGFA",  "3.4",  "4.1",  "25.6", "3.9"],
        ["CDH1",   "18.9", "20.2", "7.3",  "19.5"],
    ]

    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f, delimiter=delimiter)
        writer.writerow(header)
        writer.writerows(data)


def print_matrix(gene_names: List[str], sample_names: List[str],
                 expression: Dict[str, Dict[str, float]]) -> None:
    """Pretty-print the expression matrix."""
    # Header
    header = f"{'Gene':<10}" + "".join(f"{s:>12}" for s in sample_names)
    print(header)
    print("-" * len(header))

    for gene in gene_names:
        row = f"{gene:<10}"
        for sample in sample_names:
            row += f"{expression[gene][sample]:>12.1f}"
        print(row)


if __name__ == "__main__":
    # Create a sample CSV file
    sample_file = os.path.join(os.path.dirname(__file__), "sample_expression.csv")
    create_sample_file(sample_file)
    print(f"Created sample file: {sample_file}\n")

    # Read it back
    genes, samples, expr = read_expression_matrix(sample_file)

    print("=== Gene Expression Matrix ===\n")
    print(f"Number of genes:   {len(genes)}")
    print(f"Number of samples: {len(samples)}")
    print(f"Samples: {', '.join(samples)}\n")

    print_matrix(genes, samples, expr)

    # Also demonstrate TSV reading
    tsv_file = os.path.join(os.path.dirname(__file__), "sample_expression.tsv")
    create_sample_file(tsv_file, delimiter="\t")
    genes_tsv, samples_tsv, expr_tsv = read_expression_matrix(tsv_file, delimiter="\t")
    print(f"\nAlso read TSV file successfully: {len(genes_tsv)} genes x {len(samples_tsv)} samples")

    # Clean up
    os.remove(sample_file)
    os.remove(tsv_file)
    print("\nCleaned up temporary files.")
