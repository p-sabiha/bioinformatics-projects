Which genes change expression between a colon tumor and non-tumor tissue from the same person?

![Paired colon tissue differential expression](results/figures/volcano.png)

**4,037 of 23,760 modeled genes** passed both thresholds across 10 pairs. Expression was higher in tumors for 1,600 genes (coral) and lower for 2,437 (teal). Extracellular matrix organization was enriched 2.62-fold. [Read the interpretation](RESULTS.md).

### Reproduce

Install the [Python 3.11 dependencies](../../env/requirements.txt) and run `python run.py` here. [Walkthrough and exercises](LEARN.md) · [Gene statistics](results/tables/differential.csv) · [Selected genes](results/tables/hits.csv)

### Inputs

| Verified download | Bytes |
|---|---:|
| [GSE104836 gene counts and TPM](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104836/suppl/GSE104836_gene_exp.txt.gz) | 5,686,509 |
| [GSE104836 sample metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104836/matrix/GSE104836_series_matrix.txt.gz) | 2,972 |
| [GO biological processes 2025](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=GO_Biological_Process_2025) | 1,355,235 |
| [KEGG human 2021](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human) | 209,631 |

### Analysis

- Match 20 count headers to GEO titles, check pair completeness and discard date-like gene labels.
- Measure library sizes and detected fractions before requiring ≥10 counts in ≥10 samples.
- Examine blind variance-stabilized profiles by PCA and Pearson correlation.
- Fit a paired negative binomial model in PyDESeq2 with donor and tissue terms.
- Use Wald tests, independent filtering and Benjamini–Hochberg correction. Select adjusted P < 0.05 and absolute log₂ fold change ≥1.
- Calculate GO and KEGG overlap in GSEApy against eligible genes. Rank all available Wald statistics for KEGG GSEA with 1,000 permutations.

Ten patients limit generalization. Tissue composition can change expression and some historical gene symbols miss current pathway annotations.

### Within each donor

All 10 donors had higher tumor counts for MMP7 and COL11A1 and lower counts for SFRP1 after normalization. Each line connects the two tissues from one donor. These [three examples](results/tables/paired_counts.csv) were selected after inspecting the results.

![Paired normalized counts across ten donors](results/figures/paired_counts.png)

### Quality checks and gene sets

![Libraries and detection](results/figures/qc.png)
![Sample PCA](results/figures/pca.png)
![Sample correlations](results/figures/correlation.png)
![Average expression and change](results/figures/ma.png)
![Top genes](results/figures/heatmap.png)
![Pathway enrichment](results/figures/enrichment.png)
