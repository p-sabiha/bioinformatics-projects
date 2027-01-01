Can RNA measurements distinguish natural killer cells from cytotoxic T cells when both express NKG7?

![Blood cell communities and their proportions after quality filtering](results/figures/cell_types.png)

**2,621 of 2,700 profiles** passed quality checks, forming nine Leiden communities. NKG7 was detectable in 100% of the 154 putative natural killer cells and 95.8% of the 287 putative cytotoxic T cells. CD3D separated the groups more clearly at **8.4% versus 89.2%**. These genes helped assign the labels, so this comparison illustrates the reasoning behind them.

[Cell coordinates and labels](results/tables/cells.csv) · [Proportions](results/tables/proportions.csv) · [Marker evidence](results/tables/marker_evidence.csv) · [Learning guide](LEARN.md)

## Data and reproduction

Install the [Python 3.11 dependencies](../../env/requirements.txt), then run `python run.py` here. The first run downloads a checksum-verified file and compiles numerical routines. The analysis starts with `scanpy.datasets.pbmc3k()`, a count matrix from one healthy donor.

| PBMC3k source | Bytes |
|---|---:|
| [Scanpy H5AD used by the pipeline](https://falexwolf.de/data/pbmc3k_raw.h5ad) | 5,855,727 |
| [Original 10x Genomics v1.1.0 archive checked independently](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) | 7,621,991 |

The two sources matched across 2,700 barcodes, 32,738 gene IDs and every matrix entry.

## Analysis

- Measure [molecules, genes and mitochondrial fraction](results/tables/qc.csv) before gene filtering.
- Retain at least 600 molecules, 300–2,100 genes and less than 5% mitochondrial RNA. A 4% cutoff keeps 2,543 profiles, while 6% keeps 2,652.
- Keep 13,634 genes detected in at least three cells. Normalize to 10,000 counts per cell and apply log1p.
- Scale 2,000 highly variable genes for PCA. Build a 15-neighbor graph in 30 dimensions.
- Run Leiden at resolution 1 and display the graph with UMAP. Both use seed 42.
- [Rank markers](results/tables/ranked_markers.csv) by Wilcoxon tests and inspect [known marker combinations](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html). Encode the manual decisions as [cluster-level rules](src/annotation.py).

![Quality distributions before and after filtering](results/figures/qc.png)
![Leiden clusters in the same UMAP](results/figures/clusters.png)
![Marker detection fraction and mean log expression per cluster](results/figures/markers.png)

## Limits

Percentages describe the retained barcodes from one sample. Capture efficiency and filtering affect representation. Six platelet-like profiles warrant particular caution. No dedicated doublet caller or independent protein measurements were used. Different numerical libraries can shift the embedding and cluster assignments.
