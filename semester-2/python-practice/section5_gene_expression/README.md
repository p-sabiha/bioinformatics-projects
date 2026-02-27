# Section 5: Gene Expression & RNA-Seq (Problems 71–85)

**Problems:** 71–85 | **Difficulty:** Intermediate | **Course:** Genomics & Transcriptomics (CBS24CT606) — 4 credits, HIGH priority

---

## Why This Section

This section directly maps to the Genomics & Transcriptomics course — your highest-priority Semester 2 course.

RNA-Seq is the dominant technology for measuring gene expression. When a researcher wants to know which genes are active in a cancer cell vs. a normal cell, or which genes respond to a drug treatment, they use RNA-Seq. Understanding how to load expression data, normalize it, compute fold changes, and identify differentially expressed genes is a core competency that the course exams will test.

This section, along with Project 01 (RNA-Seq), is the most exam-relevant practice in this entire repository.

---

## Course Connection

**Genomics & Transcriptomics (CBS24CT606)** — 4 credits, HIGH priority

The computational component of this course covers:
- Reading and understanding expression matrices
- Normalization methods (RPKM, FPKM, TPM)
- Differential expression analysis concepts
- Visualization (heatmaps, volcano plots, MA plots)

All 15 problems in this section connect directly to this course content.

---

## Key Concepts to Know

**Expression Matrix**
The starting point for all RNA-Seq analysis. Rows are genes, columns are samples. Each cell contains a read count — the number of sequencing reads that mapped to that gene in that sample.

```
         Sample1  Sample2  Sample3
GeneA    1200     800      1500
GeneB    50       2000     45
GeneC    300      310      295
```

GeneB shows very different expression between Sample1/3 and Sample2 — this is what differential expression analysis is designed to detect.

**Normalization**
Raw read counts cannot be directly compared because:
1. Samples have different total read depths (some samples were sequenced more deeply)
2. Longer genes produce more reads (more targets for the sequencer to hit)

Normalization methods correct for this:
- **RPKM/FPKM:** Reads Per Kilobase per Million mapped reads (older method, per-sample)
- **TPM (Transcripts Per Million):** Preferred modern method; values across samples sum to 1 million
- **TMM/DESeq2 normalization:** Statistical methods used in dedicated DE tools

For this course, understanding TPM and RPKM conceptually and being able to compute them from scratch is sufficient.

**Fold Change**
The ratio of expression in condition A vs. condition B:
- Fold change = mean(condition A) / mean(condition B)
- Log2 fold change (log2FC) is preferred: log2FC = log2(condition A / condition B)
- log2FC of +1 means 2x upregulation; log2FC of -1 means 2x downregulation
- A gene with |log2FC| > 1 AND adjusted p-value < 0.05 is typically called differentially expressed

**Differential Expression**
Statistically identifying genes whose expression differs significantly between two conditions. The gold-standard tools are DESeq2 and edgeR (R packages), but understanding the underlying statistics — what a p-value means here, why multiple testing correction is needed — is what the course tests.

---

## Critical Problems — Exam-Essential

| Problem | Title | Why It Matters |
|---|---|---|
| **71** | Read an Expression Matrix | Loading a count matrix from a CSV/TSV file — every RNA-Seq analysis starts here |
| **72** | TPM Normalization | Implement TPM normalization from raw counts — likely to appear in exams |
| **74** | Compute Fold Change | Calculate log2 fold change between two sample groups |
| **75** | Identify Differentially Expressed Genes (DEGs) | Filter genes by fold change and p-value threshold — the core output of RNA-Seq analysis |

These four problems cover the full RNA-Seq analysis pipeline at a conceptual level. Be able to implement them from memory.

---

## All 15 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 71 | Read Expression Matrix | Load a gene-by-sample count matrix from a tab-separated file using pandas or plain Python |
| 72 | TPM Normalization | Convert raw read counts to TPM values; requires gene length information |
| 73 | RPKM / FPKM Normalization | Implement RPKM/FPKM normalization; compare with TPM results |
| 74 | Compute Fold Change | Calculate log2 fold change between two conditions (control vs. treatment) |
| 75 | Identify DEGs with Thresholds | Filter the expression matrix for genes with |log2FC| > 1 and p-value < 0.05 |
| 76 | Volcano Plot Data | Prepare data (log2FC and -log10 p-value) for a volcano plot visualization |
| 77 | Heatmap of Top DEGs | Select top 50 DEGs by fold change; format data for heatmap visualization |
| 78 | Gene Ontology Term Mapping | Given a list of DEGs, map them to GO terms using a provided annotation file |
| 79 | PCA of Expression Data | Perform principal component analysis on normalized expression data |
| 80 | Hierarchical Clustering of Samples | Cluster samples by their expression profiles to check for batch effects |
| 81 | Correlation Between Samples | Compute pairwise Pearson correlation between all samples in a dataset |
| 82 | Expression Z-Score | Compute the z-score for each gene across samples for row-normalized heatmaps |
| 83 | Read Count Depth Normalization | Scale raw counts by total library size (counts per million, CPM) |
| 84 | Detect Housekeeping Genes | Identify genes with low variance across all samples (stable expression) |
| 85 | Build an RNA-Seq Summary Report | Produce a text summary: total genes, DEGs up/down, top 10 DEGs by fold change |

---

## Recommended Order

71 → 72 → 74 → 75 (the critical path), then 73 → 76 → 77 → 82 → 83, then the remaining problems.

**Study tip:** Use a small example matrix (5 genes, 4 samples) when first implementing normalization. Compute TPM by hand for one gene, then verify your code gives the same answer. This is the fastest way to catch bugs and the best way to understand what TPM is actually doing.
