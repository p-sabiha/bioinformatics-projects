# Reading single-cell RNA profiles from blood

Peripheral blood mononuclear cells (PBMCs) include lymphocytes such as T, B and natural killer cells, as well as monocytes. Their RNA profiles differ because they carry out different jobs. Two cell types can also do similar work. Natural killer cells and cytotoxic T cells both use machinery for killing other cells. That makes them an interesting pair to examine. How much evidence would you want before giving two groups different names?

## Follow a barcode

In a droplet experiment, a **cell barcode** links molecules captured together. A second sequence, the **unique molecular identifier** (UMI), helps count copies of the same original RNA molecule only once after amplification. A barcode can capture two cells together, or RNA released by other cells. Treat it as an observed profile whose identity needs evidence.

[run.py](run.py) calls [data/download.py](data/download.py) to verify a file and open it with Scanpy. The input already passed the vendor's initial barcode selection. Each row of the resulting AnnData object represents one barcode. Columns represent genes. The sparse matrix `X` stores counts, `obs` records information about rows, and `var` describes columns. `obsm` stores several coordinates per cell, including the final two UMAP coordinates.

Try this after the first run, from the analysis folder.

```python
from data.download import download
from src.analysis import quality

raw = download()
qc = quality(raw)
barcode = "AAACATACAACCAC-1"
print(qc.loc[barcode])
print(raw[barcode, raw.var.mt].X.sum())
```

The barcode has 2,421 UMIs across 781 genes. Of those molecules, 73 belong to genes beginning with `MT-`. Dividing 73 by 2,421 gives 3.02%. Find the same barcode in [cells.csv](results/tables/cells.csv) and compare its final label with the other cells in that cluster.

## How to defend each quality cutoff

[quality()](src/analysis.py) measures counts before dropping rare genes. Removing genes first would reduce both the total and the number of genes detected. These cutoffs reflect this library's [observed distributions](results/figures/qc.png). They are choices to revisit with new samples.

| Rule for keeping a barcode | Evidence from this library | What a stricter rule could lose |
|---|---|---|
| At least 600 UMIs | Median 2,197 and first percentile about 659. The 13 below 600 carry little RNA and may give unstable estimates. | Small cells with genuinely low RNA content. |
| At least 300 genes | Median 817 and first percentile 326. The 15 below 300 have little diversity even if a few transcripts are abundant. | Real cells expressing a narrow set of genes. |
| At most 2,100 genes | The upper tail jumps from 2,033 to 2,455. Six unusually complex profiles could contain more than one cell. | Large or activated cells with broad transcription. Doublets can also fall below this cutoff. |
| Less than 5% mitochondrial RNA | Median 2.03% and 98th percentile 5.10%. The 57 above the cutoff may have lost cytoplasmic RNA during damage. | Cells with genuinely high mitochondrial activity. |

The exclusion counts overlap. Combining the rules removes 79 profiles. A loose threshold can retain damaged or mixed profiles that look like a separate community. Compare retention at 4%, 5% and 6% in the console output before trusting a rare population.

## From counts to neighbors

Read `cluster()` in [analysis.py](src/analysis.py) alongside these steps.

1. Discard genes detected in fewer than three retained profiles. An isolated observation offers little evidence for a shared pattern. For each cell, divide its remaining counts by their sum, multiply by 10,000 and take the natural logarithm of one plus each value. The scale adjustment limits depth differences, while adding one keeps zeros finite.
2. Compare gene dispersion with that of genes at similar average abundance. The most variable 2,000 go into a separate matrix for graph construction. Without this step, thousands of weakly varying genes could obscure differences. Scaling gives genes comparable influence, and clipping at 10 limits extreme positive values. The full log-normalized matrix remains available for marker review.
3. Principal component analysis (PCA) compresses correlated signals into 30 axes. Each cell becomes a point with 30 coordinates. Scanpy builds a weighted neighborhood graph using 15 neighbors. A smaller neighborhood emphasizes local differences. Large neighborhoods can connect otherwise distinct groups.
4. Leiden finds communities with many internal connections. A method such as k-means would require choosing the number of groups in advance. Leiden instead has a resolution setting that affects the granularity of the answer. In a pilot at 0.55 the cytotoxic profiles grouped together. Resolution 1 permitted inspection of the two marker patterns separately. This is an exploratory choice.
5. UMAP arranges the graph in two dimensions. Both [maps](src/plots.py) reuse exactly the same coordinates. Switch between the [cluster map](results/figures/clusters.png) and [cell-type map](results/figures/cell_types.png). The identities change how we describe the points, while their positions stay fixed. A large gap between islands has no calibrated biological meaning.

## How to check a manual annotation

`rank_markers()` compares each community with all other cells using a Wilcoxon rank-sum test with tie correction. Many cells share zero expression, so ties matter. The [ranked table](results/tables/ranked_markers.csv) saves 30 genes per community. Adjusted p-values help order exploratory evidence, but the same profiles helped define the communities. One donor cannot establish a reproducible population difference.

Use the [marker panel](results/figures/markers.png) to check the [canonical PBMC markers](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html). Larger dots mean a larger share of cells had a nonzero measurement. Color reports the average log-normalized value across all members, including zeros. [annotation.py](src/annotation.py) records the manual interpretation as rules on detection fractions. The rules were chosen after examining these profiles. They are specific to this exercise. A changed clustering can produce an unresolved group.

| Cluster in this run | Interpretation | Evidence and caveat |
|---|---|---|
| 0 and 2 | CCR7-rich and IL7R-rich T | Both express CD3D. CCR7 is more frequent in 0, IL7R and S100A4 in 2. Ribosomal genes dominate the top ranks in 0, so the labels describe marker patterns without assuming a maturation stage. |
| 1 | B | CD79A and MS4A1 lead the ranked list. |
| 3 and 4 | Two monocyte groups | LYZ and CST3 are common to both. FCGR3A and MS4A7 favor 3, CD14 and S100A8 favor 4. |
| 5 and 6 | Natural killer and cytotoxic T | Both express NKG7. GNLY appears in 97.4% of 5 and 31.0% of 6. CD3D shows the opposite pattern, and CD8A supports the T-cell interpretation in 6. |
| 7 | Platelet-like | All six profiles have PPBP and PF4. Platelets can accompany the PBMC preparation. Six observations provide little precision. |
| 8 | Dendritic-like | FCER1A ranks first and occurs with CST3. The shared myeloid markers make CST3 alone uninformative. |

## Four interview questions

**Why can a gene be present in only a fraction of cells with the same label?** A cell may have few transcripts and the assay samples only a fraction of them. Biological variability matters too. A zero can mean an undetected molecule.

**Where would doublets appear?** A mixed profile may express incompatible markers or have unusually high gene complexity. Similar cell types captured together can look ordinary. The upper gene cutoff alone cannot identify every doublet.

**Why do the marker tests use more than 2,000 genes?** Feature selection serves the graph. A recognizable marker can be useful for interpretation even when its dispersion falls below the selection cutoff.

**What would support a claim about a disease?** A comparison needs several independent donors per group. One strategy aggregates counts within each donor and cell type before testing. Thousands of cells from a single donor share the same biological source.

## Five exercises with checks

1. In Python, run `qc.loc[qc.pct_counts_mt >= 5].shape` and compare with `(~qc.keep).sum()`. Expect 57 mitochondrial exclusions and 79 total exclusions. Count overlapping failures to explain the difference.
2. Call `keep_barcodes(qc, max_mt=4)` from [analysis.py](src/analysis.py). Expect 2,543 retained profiles. Repeat at 6% and expect 2,652. Compare which original labels disappear under stricter filtering by joining on barcode.
3. Pass `qc.iloc[::-1]` into `cluster(raw, ...)`. Expect a barcode alignment error before filtering. Restore the order with `qc.loc[raw.obs_names]` and explain why matching dimensions alone would miss the bug.
4. Run `cluster(raw, qc, resolution=0.55)` and inspect NKG7, CD3D and GNLY with `marker_summary()`. Expect a broader cytotoxic community. Do not assume its cluster number stays fixed. Examine detection fractions before reusing a label.
5. Recalculate the [composition table](results/tables/proportions.csv) after removing platelet-like profiles in memory. Expect a denominator of 2,615 and a slightly larger percentage for every remaining label. Explain why none of their absolute counts increased.
