# RNA-Seq Differential Expression Analysis

## Problem Statement

RNA-Seq (RNA Sequencing) is a high-throughput sequencing technique used to quantify gene expression levels across the entire transcriptome. A fundamental question in transcriptomics is: **which genes are differentially expressed between two biological conditions?**

For example, comparing gene expression between cancer tissue (Treatment) and healthy tissue (Control) can reveal genes that drive disease progression — potential biomarker and drug targets.

This project implements a simplified differential expression analysis pipeline from scratch, processing a gene expression count matrix to identify statistically significant up-regulated and down-regulated genes.

## Solution Approach

1. **Read expression data** — Parse a gene expression matrix (genes x samples) and sample metadata.
2. **Group samples** — Separate samples into Treatment and Control groups.
3. **Calculate statistics** — For each gene, compute mean expression per group, fold change, and log2 fold change.
4. **Statistical testing** — Perform a two-sample t-test (Welch's) for each gene to obtain p-values.
5. **Multiple testing correction** — Apply Benjamini-Hochberg FDR correction.
6. **Classify genes** — Identify significantly up/down-regulated genes using thresholds (|log2FC| > 1 and adjusted p-value < 0.05).
7. **Generate outputs** — Produce a summary report and volcano plot data (log2FC vs -log10 p-value).

## Key Concepts

| Concept | Description |
|---|---|
| **RNA-Seq** | Sequencing technique to measure transcript abundance |
| **Gene Expression Matrix** | Table of read counts — rows are genes, columns are samples |
| **Fold Change (FC)** | Ratio of mean expression: Treatment / Control |
| **Log2 Fold Change** | log2(FC) — symmetric scale where +1 = doubled, -1 = halved |
| **t-test** | Statistical test comparing means of two groups |
| **p-value** | Probability of observing the result under the null hypothesis |
| **FDR (False Discovery Rate)** | Adjusted p-value correcting for multiple comparisons |
| **Volcano Plot** | Scatter plot of log2FC (x) vs -log10(p-value) (y) |
| **Up-regulated** | Genes with significantly higher expression in Treatment |
| **Down-regulated** | Genes with significantly lower expression in Treatment |

## Files

```
01_rna_seq_analysis/
├── README.md                  # This file
├── src/
│   └── analysis.py            # Main analysis script
├── data/
│   ├── expression_data.csv    # Gene expression count matrix
│   └── sample_info.csv        # Sample metadata
└── output/                    # Results written here
    ├── de_results.csv         # Full differential expression table
    ├── volcano_data.csv       # Volcano plot coordinates
    └── summary_report.txt     # Text summary of analysis
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 01_rna_seq_analysis` | `cd 01_rna_seq_analysis` |
| `python src\analysis.py` | `python3 src/analysis.py` |

No external libraries required — uses only Python 3 standard library.

## Expected Output

1. **de_results.csv** — Table with columns: gene, mean_control, mean_treatment, fold_change, log2_fold_change, p_value, adjusted_p_value, regulation
2. **volcano_data.csv** — Columns: gene, log2_fold_change, neg_log10_pvalue, significant
3. **summary_report.txt** — Human-readable summary including:
   - Total genes analyzed
   - Number of up/down-regulated genes
   - Top up-regulated and down-regulated genes by fold change
   - Quality metrics

Example summary snippet:
```
=== RNA-Seq Differential Expression Analysis Report ===
Total genes analyzed: 30
Significantly differentially expressed: 12
  Up-regulated:   7
  Down-regulated:  5
```

## Skills Demonstrated

- Parsing and processing tabular biological data (CSV)
- Statistical computation (mean, standard deviation, t-test)
- Multiple testing correction (Benjamini-Hochberg)
- Biological data interpretation (fold change, regulation direction)
- Report generation and data export
- Clean Python 3 code with type hints and docstrings
